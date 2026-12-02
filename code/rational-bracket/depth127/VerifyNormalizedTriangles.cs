using System;
using System.IO;
using System.Numerics;
using System.Threading.Tasks;
using ToeplitzCertificate;

// Input is produced by verify_triangles.py from exact rational parameters.
internal sealed class VerifyTriangles
{
    private int mesh, M, Q, D, cutoff, h, jobs;
    private readonly int outputScale = 1048576;
    private readonly BigInteger rowScale = 64;
    private ExactMixedRows evaluator;
    private int[][] alpha;
    private int[][] inverse;
    private int inverseScale;
    private long[,] weights;
    private bool checkWeight;
    private BigInteger smallestLower, smallestMetric;
    private int[] limitingS, limitingD;
    private int limitingIndex;
    private long nonPositiveMetricCount;

    private static int[] ReadInts(BinaryReader input, int count)
    {
        var entries = new int[count];
        for (int i=0; i<count; ++i) entries[i]=input.ReadInt32();
        return entries;
    }

    private VerifyTriangles(string filename, int jobs)
    {
        this.jobs=jobs;
        using (var input = new BinaryReader(File.OpenRead(filename)))
        {
            mesh=input.ReadInt32(); M=input.ReadInt32(); Q=input.ReadInt32();
            cutoff=input.ReadInt32(); int power=input.ReadInt32(); D=power+4;
            int count=input.ReadInt32();
            int[] gaps=ReadInts(input,count), depths=ReadInts(input,count);
            if (Q != 2*M*D || Q%mesh!=0 || M%mesh!=0 || cutoff%(2*D)!=0)
                throw new ArgumentException("Chamber mesh alignment.");
            foreach (int v in gaps) if (v%(2*D)!=0) throw new ArgumentException("Gap alignment.");
            foreach (int v in depths) if (v%(2*D)!=0) throw new ArgumentException("Depth alignment.");
            h=Q/mesh;
            weights=new long[mesh+1,2*mesh+1];
            for (int j=0;j<=mesh;++j) for(int i=0;i<=2*mesh;++i)
            { weights[j,i]=input.ReadInt64(); if(weights[j,i]<=0) checkWeight=true; }
            int size=(D+1)*(D+2)/2;
            alpha=new int[size][]; inverse=new int[size][];
            inverseScale=input.ReadInt32();
            for (int i=0;i<size;++i) alpha[i]=ReadInts(input,3);
            for (int i=0;i<size;++i) inverse[i]=ReadInts(input,size);
            if (input.BaseStream.Position!=input.BaseStream.Length) throw new ArgumentException("Unexpected data.");
            evaluator=new ExactMixedRows(mesh,Q,cutoff,power,gaps,depths,weights,rowScale,true);
        }
    }

    private static long Floor(BigInteger value, BigInteger denominator)
    {
        BigInteger remainder;
        BigInteger quotient=BigInteger.DivRem(value, denominator,out remainder);
        return checked((long)(remainder.Sign<0 ? quotient-1:quotient));
    }

    private sealed class Strip
    {
        public long[][] lo, hi, z;
        public BigInteger[][] metric;
        public Strip(int depth, bool keepWeights)
        {
            lo=new long[depth][]; hi=new long[depth][];
            metric=new BigInteger[depth][];
            if (keepWeights) z=new long[depth][];
        }
    }

    private void Fill(Strip strip, int j0)
    {
        const int levelNumerator=9999, levelDenominator=10000;
        BigInteger denominator=(BigInteger)Q*Q*h*h*rowScale*levelDenominator;
        Parallel.For(0,strip.lo.Length,new ParallelOptions {MaxDegreeOfParallelism=jobs}, delegate(int j)
        {
            int d=j0+j;
            int last=2*Q-d, first=cutoff+d;
            long[] lows=new long[last+1], highs=new long[last+1];
            long[] zValues=checkWeight ? new long[last+1]:null;
            var metrics=new BigInteger[last+1];
            for (int s=first;s<=last;++s)
            {
                BigInteger z=evaluator.WeightNumerator(s,d);
                var row=evaluator.Evaluate(s,d);
                metrics[s]=z*((BigInteger)s*s-(BigInteger)d*d);
                BigInteger metric=levelNumerator*rowScale*metrics[s];
                lows[s]=Floor(outputScale*(metric-levelDenominator*row.Upper*h*h),denominator);
                highs[s]=-Floor(-outputScale*(metric-levelDenominator*row.Lower*h*h),denominator);
                if(checkWeight)zValues[s]=checked((long)z);
            }
            strip.lo[j]=lows; strip.hi[j]=highs;
            strip.metric[j]=metrics;
            if(checkWeight) strip.z[j]=zValues;
        });
    }

    // Locations given in chamber units; sample indices in the strip are integers.
    private long Check(Strip strip,int j0,int[] xs,int[] ys)
    {
        int n=alpha.Length;
        long[] low=new long[n], high=new long[n], z=new long[n];
        var metrics=new BigInteger[n];
        for(int r=0;r<n;++r)
        {
            int[] a=alpha[r];
            int s=a[0]*xs[0]+a[1]*xs[1]+a[2]*xs[2];
            int d=a[0]*ys[0]+a[1]*ys[1]+a[2]*ys[2]-j0;
            low[r]=strip.lo[d][s]; high[r]=strip.hi[d][s];
            metrics[r]=strip.metric[d][s];
            if(checkWeight) z[r]=strip.z[d][s];
        }
        long minimum=long.MaxValue;
        for(int r=0;r<n;++r)
        {
            // The transform can have large terms offsetting one another.
            // BigInteger keeps those cancellations exact.
            BigInteger b=0,w=0,m=0;
            int[] coefficients=inverse[r];
            for(int i=0;i<n;++i)
            {
                int k=coefficients[i];
                if(k==0) continue;
                b+=(BigInteger)k*(k>0?low[i]:high[i]);
                m+=(BigInteger)k*metrics[i];
                if(checkWeight) w+=(BigInteger)k*z[i];
            }
            if(b.Sign<=0 || (checkWeight && w.Sign<=0))
                throw new ArithmeticException(String.Format("Nonpositive coefficient at ({0},{1}), Bernstein {2}, lower {3}, weight {4}",xs[0],ys[0],r,b,w));
            // A nonpositive metric coefficient imposes no upper restriction
            // on the amount subtracted from the original multiplier.
            if(m.Sign<=0) ++nonPositiveMetricCount;
            else if(smallestMetric.IsZero || b*smallestMetric<smallestLower*m)
            {
                smallestLower=b; smallestMetric=m;
                limitingS=xs; limitingD=ys; limitingIndex=r;
            }
            // Saturation affects the printed lower bound only.
            minimum=Math.Min(minimum,(long)BigInteger.Min(b,long.MaxValue));
        }
        return minimum;
    }

    private void Run(int begin, int end)
    {
        int boundary=cutoff/D, width=2*M;
        if(begin<0 || end>width-boundary/2 || begin>=end) throw new ArgumentException("Invalid strip.");
        long count=0, minimum=long.MaxValue;
        for(int j=begin;j<end;j+=4)
        {
            int next=Math.Min(end,j+4);
            var strip=new Strip((next-j)*D+1,checkWeight);
            Fill(strip,j*D);
            for(int k=j;k<next;++k) for(int i=k+boundary;i<2*width-k;++i)
            {
                int[] x={i,i+1,i+1,i}, y={k,k,k+1,k+1};
                int[][] tris=((i+k)%2==0)?new[]{new[]{0,1,2},new[]{0,2,3}}:new[]{new[]{0,1,3},new[]{1,2,3}};
                foreach(int[] t in tris)
                {
                    int[] xs={x[t[0]],x[t[1]],x[t[2]]},ys={y[t[0]],y[t[1]],y[t[2]]};
                    bool valid=true;
                    for(int h0=0;h0<3;++h0) if(xs[h0]<boundary+ys[h0] || xs[h0]>2*width-ys[h0]) valid=false;
                    if(!valid)continue;
                    minimum=Math.Min(minimum,Check(strip,j*D,xs,ys)); ++count;
                }
            }
            Console.WriteLine("Through strip {0}, triangles {1}, minimum {2}/{3}",next,count,minimum,(long)outputScale*inverseScale);
        }
        if(begin==0 && end==width-boundary/2 && count!=2L*end*end)
            throw new ArithmeticException("Incomplete triangle cover.");
        if(smallestMetric.IsZero) throw new ArithmeticException("No positive metric coefficient.");
        BigInteger numerator=smallestLower*Q*Q*h*h, denominator=smallestMetric*outputScale;
        BigInteger common=BigInteger.GreatestCommonDivisor(numerator,denominator);
        const long ratioScale=100000000;
        long ratio=Floor(ratioScale*numerator,denominator);
        long beta=(9999*ratioScale/10000)-ratio;
        Console.WriteLine("Nonpositive metric coefficients: {0}.",nonPositiveMetricCount);
        Console.WriteLine("Limiting triangle: s=({0}), d=({1}), Bernstein index {2}.",
            String.Join(",",limitingS),String.Join(",",limitingD),limitingIndex);
        Console.WriteLine("Certified normalized slack at least {0}/{1} (downward rounding {2}/{3}).",
            numerator/common,denominator/common,ratio,ratioScale);
        Console.WriteLine("Certified mixed multiplier at most {0}/{1}.",beta,ratioScale);
    }

    public static void Main(string[] args)
    {
        var verifier=new VerifyTriangles(args[0],int.Parse(args[1]));
        int end=verifier.Q/verifier.D-verifier.cutoff/(2*verifier.D);
        verifier.Run(args.Length>2?int.Parse(args[2]):0,args.Length>3?int.Parse(args[3]):end);
    }
}
