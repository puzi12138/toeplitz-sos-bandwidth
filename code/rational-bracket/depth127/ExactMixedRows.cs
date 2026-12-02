using System;
using System.Numerics;

namespace ToeplitzCertificate
{
    /// <summary>Encloses four times the raw mixed Schur numerator, without floating point.</summary>
    public sealed class ExactMixedRows
    {
        public struct Interval
        {
            public BigInteger Lower;
            public BigInteger Upper;
        }

        private readonly int fineDenominator;
        private readonly int twiceMinimumDepth;
        private readonly int cellWidth;
        private readonly int power;
        private readonly int[] twiceBreaks;
        private readonly int[] twiceCutoffs;
        private readonly BigInteger[] cutoffPowers;
        private readonly long[,] weights;
        private readonly BigInteger scale;
        private readonly MomentAxis differenceAxis;
        private readonly MomentAxis sumAxis;
        private readonly int[] momentFactors;
        private readonly BigInteger baseDenominator;

        /// <summary>
        /// Weight indices are [depth difference, depth sum] in coarse grid units.
        /// The three doubled depth inputs have denominator coordinateDenominator.
        /// A zero cutoff means residual fraction zero on its gap interval.
        /// </summary>
        public ExactMixedRows(int mesh, int coordinateDenominator, int minimumDepthTimesTwo,
                              int residualPower, int[] breaksTimesTwo, int[] cutoffsTimesTwo,
                              long[,] nodeWeights, BigInteger fixedScale)
            : this(mesh, coordinateDenominator, minimumDepthTimesTwo, residualPower, breaksTimesTwo,
                   cutoffsTimesTwo, nodeWeights, fixedScale, false)
        {
        }

        /// <summary>Optional fixed-point primitive tables accelerate repeated evaluations.</summary>
        public ExactMixedRows(int mesh, int coordinateDenominator, int minimumDepthTimesTwo,
                              int residualPower, int[] breaksTimesTwo, int[] cutoffsTimesTwo,
                              long[,] nodeWeights, BigInteger fixedScale, bool useMomentTable)
        {
            if (mesh < 1 || coordinateDenominator < mesh || coordinateDenominator % mesh != 0 ||
                coordinateDenominator > Int32.MaxValue / 8 || minimumDepthTimesTwo < 0 ||
                minimumDepthTimesTwo >= 2 * coordinateDenominator || residualPower < 1 ||
                residualPower > 3 || fixedScale.Sign <= 0 || breaksTimesTwo.Length == 0 ||
                breaksTimesTwo.Length != cutoffsTimesTwo.Length || breaksTimesTwo[0] != 0 ||
                nodeWeights.GetLength(0) != mesh + 1 || nodeWeights.GetLength(1) != 2 * mesh + 1)
                throw new ArgumentException("Invalid grid, depth, power, profile, scale or weight dimensions.");

            fineDenominator = coordinateDenominator;
            twiceMinimumDepth = minimumDepthTimesTwo;
            cellWidth = coordinateDenominator / mesh;
            power = residualPower;
            twiceBreaks = (int[])breaksTimesTwo.Clone();
            twiceCutoffs = (int[])cutoffsTimesTwo.Clone();
            cutoffPowers = new BigInteger[twiceCutoffs.Length];
            weights = (long[,])nodeWeights.Clone();
            scale = fixedScale;

            for (int i = 0; i < twiceBreaks.Length; ++i)
            {
                if (twiceCutoffs[i] < 0 || twiceCutoffs[i] > Int32.MaxValue / 4 ||
                    twiceBreaks[i] > 2 * coordinateDenominator ||
                    (i != 0 && twiceBreaks[i] <= twiceBreaks[i - 1]))
                    throw new ArgumentException("Invalid transfer interval.");
                cutoffPowers[i] = BigInteger.Pow(new BigInteger(twiceCutoffs[i]), power);
            }

            // For powers 1 through 3 these are the least common multiples of
            // (j+1)(j+2), 0 <= j <= power+1.
            int common = power == 1 ? 12 : 60;
            momentFactors = new int[power + 2];
            for (int k = 0; k < momentFactors.Length; ++k)
                momentFactors[k] = common / ((k + 1) * (k + 2));
            baseDenominator = (BigInteger)common * cellWidth * cellWidth;
            differenceAxis = new MomentAxis(weights, false, cellWidth, power + 1);
            sumAxis = new MomentAxis(weights, true, cellWidth, power + 1);
            if (useMomentTable)
            {
                BigInteger maxWeight = BigInteger.One;
                foreach (long value in weights)
                    maxWeight = BigInteger.Max(maxWeight, BigInteger.Abs(new BigInteger(value)));
                BigInteger momentScale = (BigInteger)Int64.MaxValue / (16 * (BigInteger)cellWidth * maxWeight);
                if (momentScale < 1)
                    throw new ArgumentException("Node weights are too large for primitive tables.");
                differenceAxis.BuildTable(fineDenominator, momentScale);
                sumAxis.BuildTable(fineDenominator, momentScale);
            }
        }

        /// <summary>
        /// The exact bilinear weight at (s,d), multiplied by cellWidth squared.
        /// </summary>
        public BigInteger WeightNumerator(int s, int d)
        {
            int i = Math.Min(s / cellWidth, weights.GetLength(1) - 2);
            int j = Math.Min(d / cellWidth, weights.GetLength(0) - 2);
            int ds = s - i * cellWidth;
            int dd = d - j * cellWidth;
            return (BigInteger)(cellWidth - dd) * (cellWidth - ds) * weights[j, i] +
                   (BigInteger)(cellWidth - dd) * ds * weights[j, i + 1] +
                   (BigInteger)dd * (cellWidth - ds) * weights[j + 1, i] +
                   (BigInteger)dd * ds * weights[j + 1, i + 1];
        }

        /// <summary>
        /// The exact row lies between Lower and Upper, inclusive, in units
        /// 1/(coordinateDenominator^2 * fixedScale). Arguments use the same
        /// coordinate denominator as the doubled depth inputs.
        /// </summary>
        public Interval Evaluate(int s, int d)
        {
            int maximumDifference = Math.Min(s - twiceMinimumDepth, 2 * fineDenominator - s);
            if (d < 0 || d > maximumDifference)
                throw new ArgumentOutOfRangeException("d", "The row lies outside the physical depth band.");

            int fold = Math.Min(s, 2 * fineDenominator - s);
            int[] knots = new int[3 * twiceBreaks.Length + 6];
            BigInteger[] previousMoments = new BigInteger[power + 2];
            BigInteger[] nextMoments = new BigInteger[power + 2];
            BigInteger[] transfer = new BigInteger[power + 1];
            Interval result = new Interval();
            Integrate(s, d, fold, d + twiceMinimumDepth, 2 * fineDenominator - d,
                      0, differenceAxis, knots, previousMoments, nextMoments, transfer, ref result);
            for (int sign = -1; sign <= 1; sign += 2)
                Integrate(s, d, fold, 0, maximumDifference, sign, sumAxis, knots,
                          previousMoments, nextMoments, transfer, ref result);
            return result;
        }

        private static void AddKnot(int[] knots, ref int count, int x, int begin, int end)
        {
            if (x > begin && x < end)
                knots[count++] = x;
        }

        private struct Piece
        {
            public bool Active;
            public int Left;
            public int Right;
            public int LengthConstant;
            public int LengthSlope;
            public int DepthConstant;
            public int DepthSlope;
            public int CutoffIndex;

            public bool SamePolynomial(Piece other)
            {
                return LengthConstant == other.LengthConstant && LengthSlope == other.LengthSlope &&
                       CutoffIndex == other.CutoffIndex && DepthConstant == other.DepthConstant &&
                       DepthSlope == other.DepthSlope;
            }
        }

        private void Integrate(int s, int d, int fold, int begin, int end, int sign,
                               MomentAxis axis, int[] knots, BigInteger[] previousMoments,
                               BigInteger[] nextMoments, BigInteger[] transfer, ref Interval result)
        {
            if (begin >= end)
                return;
            int count = 0;
            knots[count++] = begin;
            knots[count++] = end;
            if (sign == 0)
            {
                AddKnot(knots, ref count, fold, begin, end);
                AddKnot(knots, ref count, 2 * fineDenominator - fold, begin, end);
                AddKnot(knots, ref count, s, begin, end);
            }
            else
                AddKnot(knots, ref count, d, begin, end);

            for (int i = 0; i < twiceBreaks.Length; ++i)
            {
                int gap = twiceBreaks[i];
                if (sign == -1)
                    AddKnot(knots, ref count, gap - d, begin, end);
                else
                {
                    int center = sign == 0 ? s : d;
                    AddKnot(knots, ref count, center - gap, begin, end);
                    AddKnot(knots, ref count, center + gap, begin, end);
                }
                int cutoff = twiceCutoffs[i];
                if (cutoff != 0)
                    AddKnot(knots, ref count, sign == 0 ? cutoff - d : sign * (cutoff - s), begin, end);
            }

            Array.Sort(knots, 0, count);
            int outerCoordinate = sign == 0 ? d : s;
            int lastMomentAt = -1;
            Piece run = new Piece();
            for (int k = 0; k < count - 1; ++k)
            {
                int left = knots[k];
                int right = knots[k + 1];
                if (left == right)
                    continue;
                Piece piece = SelectPiece(s, d, fold, sign, left, right);
                if (run.Active)
                {
                    if (piece.Active && run.SamePolynomial(piece))
                    {
                        run.Right = right;
                        continue;
                    }
                    Accumulate(run, sign, axis, outerCoordinate, transfer, ref lastMomentAt,
                               ref previousMoments, ref nextMoments, ref result);
                }
                run = piece;
            }
            if (run.Active)
                Accumulate(run, sign, axis, outerCoordinate, transfer, ref lastMomentAt,
                           ref previousMoments, ref nextMoments, ref result);
        }

        private Piece SelectPiece(int s, int d, int fold, int sign, int left, int right)
        {
            int midpointTwice = left + right;
            Piece piece = new Piece { Left = left, Right = right };
            int gapTwice;
            if (sign == 0)
            {
                piece.LengthConstant = midpointTwice < 2 * fold ? -d :
                    midpointTwice > 2 * (2 * fineDenominator - fold) ?
                    2 * fineDenominator - d : fold - d;
                piece.LengthSlope = midpointTwice < 2 * fold ? 1 :
                    midpointTwice > 2 * (2 * fineDenominator - fold) ? -1 : 0;
                piece.DepthConstant = midpointTwice < 2 * s ? d : s + d;
                piece.DepthSlope = midpointTwice < 2 * s ? 1 : 0;
                gapTwice = Math.Abs(2 * s - midpointTwice);
            }
            else
            {
                piece.LengthConstant = midpointTwice < 2 * d ? fold - d : fold;
                piece.LengthSlope = midpointTwice < 2 * d ? 0 : -1;
                piece.DepthConstant = midpointTwice < 2 * d ? s : s + sign * d;
                piece.DepthSlope = midpointTwice < 2 * d ? sign : 0;
                gapTwice = Math.Abs(2 * d - sign * midpointTwice);
            }
            if (piece.LengthConstant == 0 && piece.LengthSlope == 0)
                return piece;

            int profileIndex = GapInterval(gapTwice);
            int cutoff = twiceCutoffs[profileIndex];
            bool saturated = cutoff != 0 && 2 * piece.DepthConstant + piece.DepthSlope * midpointTwice >= 2 * cutoff;
            if ((sign == 0 && cutoff == 0) || (sign != 0 && saturated))
                return piece;

            piece.Active = true;
            piece.CutoffIndex = profileIndex;
            if (cutoff == 0 || saturated)
            {
                piece.CutoffIndex = -1;
                piece.DepthConstant = 0;
                piece.DepthSlope = 0;
            }
            return piece;
        }

        private void Accumulate(Piece piece, int sign, MomentAxis axis, int outerCoordinate,
                                BigInteger[] transfer, ref int lastMomentAt, ref BigInteger[] previousMoments,
                                ref BigInteger[] nextMoments, ref Interval result)
        {
            int transferDegree = 0;
            BigInteger cutoffDenominator = piece.CutoffIndex < 0 ? BigInteger.One : cutoffPowers[piece.CutoffIndex];
            if (piece.CutoffIndex < 0)
                transfer[0] = BigInteger.One;
            else
            {
                transferDegree = piece.DepthSlope == 0 ? 0 : power;
                for (int j = 0; j <= transferDegree; ++j)
                {
                    int binomial = j == 0 || j == power ? 1 : power;
                    BigInteger coefficient = binomial * BigInteger.Pow(new BigInteger(piece.DepthConstant), power - j);
                    if (axis.HasTable && j != 0)
                        coefficient *= BigInteger.Pow(new BigInteger(fineDenominator), j);
                    if (piece.DepthSlope == -1 && j % 2 == 1)
                        coefficient = -coefficient;
                    transfer[j] = sign == 0 ? coefficient : -coefficient;
                }
                if (sign != 0)
                    transfer[0] += cutoffPowers[piece.CutoffIndex];
            }

            int lastPower = transferDegree + (piece.LengthSlope == 0 ? 0 : 1);
            if (axis.HasTable)
            {
                BigInteger explicitDenominator = cutoffDenominator * axis.TableDenominator;
                BigInteger center = BigInteger.Zero;
                BigInteger radius = BigInteger.Zero;
                for (int j = 0; j <= lastPower; ++j)
                {
                    BigInteger coefficient = j <= transferDegree ? piece.LengthConstant * transfer[j] : BigInteger.Zero;
                    if (j != 0 && piece.LengthSlope != 0)
                        coefficient += (piece.LengthSlope * fineDenominator) * transfer[j - 1];
                    center += coefficient * axis.TableDifference(piece.Left, piece.Right, outerCoordinate, j);
                    radius += BigInteger.Abs(coefficient);
                }
                radius *= cellWidth;
                BigInteger multiplier = scale * fineDenominator;
                result.Lower += Floor(multiplier * (center - radius), explicitDenominator);
                result.Upper -= Floor(-multiplier * (center + radius), explicitDenominator);
                return;
            }

            if (lastMomentAt != piece.Left)
                axis.Values(piece.Left, outerCoordinate, previousMoments);
            axis.Values(piece.Right, outerCoordinate, nextMoments);
            BigInteger numerator = BigInteger.Zero;
            for (int j = 0; j <= lastPower; ++j)
            {
                BigInteger coefficient = j <= transferDegree ? piece.LengthConstant * transfer[j] : BigInteger.Zero;
                if (j != 0 && piece.LengthSlope != 0)
                    coefficient += piece.LengthSlope * transfer[j - 1];
                numerator += coefficient * (nextMoments[j] - previousMoments[j]) * momentFactors[j];
            }
            BigInteger normalizedNumerator = scale * numerator;
            BigInteger normalizedDenominator = baseDenominator * cutoffDenominator;
            BigInteger remainder;
            BigInteger quotient = BigInteger.DivRem(normalizedNumerator, normalizedDenominator, out remainder);
            result.Lower += remainder.Sign < 0 ? quotient - 1 : quotient;
            result.Upper += remainder.Sign > 0 ? quotient + 1 : quotient;
            BigInteger[] swap = previousMoments;
            previousMoments = nextMoments;
            nextMoments = swap;
            lastMomentAt = piece.Right;
        }

        private static BigInteger Floor(BigInteger numerator, BigInteger positiveDenominator)
        {
            BigInteger remainder;
            BigInteger quotient = BigInteger.DivRem(numerator, positiveDenominator, out remainder);
            return remainder.Sign < 0 ? quotient - 1 : quotient;
        }

        // GapInterval receives twice a doubled-gap coordinate, so midpoints
        // never have to be rounded when choosing the active interval.
        private int GapInterval(int gapTwice)
        {
            int low = 0;
            int high = twiceBreaks.Length;
            while (high - low > 1)
            {
                int mid = (low + high) / 2;
                if (2 * twiceBreaks[mid] <= gapTwice)
                    low = mid;
                else
                    high = mid;
            }
            return low;
        }

        private sealed class MomentAxis
        {
            private readonly int h;
            private readonly int degree;
            private readonly long[][] axisWeights;
            private readonly BigInteger[][][] prefixes;
            private readonly BigInteger[][] powers;
            private readonly BigInteger[] hPowers;
            private long[][][] table;

            public bool HasTable { get { return table != null; } }
            public BigInteger TableDenominator { get; private set; }

            public MomentAxis(long[,] values, bool transpose, int width, int highestDegree)
            {
                h = width;
                degree = highestDegree;
                int m = values.GetLength(transpose ? 1 : 0);
                int n = values.GetLength(transpose ? 0 : 1);
                hPowers = Powers(h, degree + 2);
                powers = new BigInteger[(n - 1) * h + 1][];
                for (int i = 0; i < powers.Length; ++i)
                    powers[i] = Powers(i, degree + 2);
                axisWeights = new long[m][];
                prefixes = new BigInteger[m][][];
                for (int row = 0; row < m; ++row)
                {
                    axisWeights[row] = new long[n];
                    for (int i = 0; i < n; ++i)
                        axisWeights[row][i] = transpose ? values[i, row] : values[row, i];
                    prefixes[row] = BuildPrefix(axisWeights[row]);
                }
            }

            private static BigInteger[] Powers(int x, int degree)
            {
                BigInteger[] result = new BigInteger[degree + 1];
                result[0] = BigInteger.One;
                for (int i = 1; i <= degree; ++i)
                    result[i] = result[i - 1] * x;
                return result;
            }

            private BigInteger[][] BuildPrefix(long[] values)
            {
                BigInteger[][] result = new BigInteger[degree + 1][];
                BigInteger[][] coarsePowers = new BigInteger[values.Length][];
                for (int i = 0; i < values.Length; ++i)
                    coarsePowers[i] = Powers(i, degree + 2);
                for (int j = 0; j <= degree; ++j)
                {
                    result[j] = new BigInteger[values.Length];
                    for (int i = 0; i < values.Length - 1; ++i)
                    {
                        BigInteger slope = (BigInteger)values[i + 1] - values[i];
                        BigInteger constant = values[i] - i * slope;
                        result[j][i + 1] = result[j][i] +
                            (j + 2) * constant * (coarsePowers[i + 1][j + 1] - coarsePowers[i][j + 1]) +
                            (j + 1) * slope * (coarsePowers[i + 1][j + 2] - coarsePowers[i][j + 2]);
                    }
                }
                return result;
            }

            // Fine units. For each j write (j+1)(j+2) h^2 times the integral
            // of X^j z(X,y) from 0 to x. The prefactors clear both linear
            // interpolation denominators and both monomial integrals.
            public void Values(int x, int y, BigInteger[] output)
            {
                int inner = x / h;
                int outer = Math.Min(y / h, axisWeights.Length - 2);
                int ry = y - outer * h;
                int x0 = inner * h;
                BigInteger[][] lower = prefixes[outer];
                BigInteger[][] upper = prefixes[outer + 1];
                for (int j = 0; j <= degree; ++j)
                    output[j] = ((h - ry) * lower[j][inner] + ry * upper[j][inner]) * hPowers[j + 2];
                if (x == x0)
                    return;

                long[] below = axisWeights[outer];
                long[] above = axisWeights[outer + 1];
                BigInteger atLeft = (BigInteger)(h - ry) * below[inner] + (BigInteger)ry * above[inner];
                BigInteger atRight = (BigInteger)(h - ry) * below[inner + 1] + (BigInteger)ry * above[inner + 1];
                BigInteger slope = atRight - atLeft;
                BigInteger constant = h * atLeft - x0 * slope;
                BigInteger[] px = powers[x];
                BigInteger[] p0 = powers[x0];
                for (int j = 0; j <= degree; ++j)
                    output[j] += (j + 2) * constant * (px[j + 1] - p0[j + 1]) +
                                 (j + 1) * slope * (px[j + 2] - p0[j + 2]);
            }

            // Store floor(S * integral_0^(x/Q) u^j z(u,y) du) at every fine
            // inner-grid point and at each coarse outer-grid vertex. All
            // arithmetic in the construction is integral.
            public void BuildTable(int denominator, BigInteger momentScale)
            {
                TableDenominator = momentScale * h;
                table = new long[degree + 1][][];
                for (int j = 0; j <= degree; ++j)
                {
                    BigInteger divisor = (j + 1) * (j + 2) * (BigInteger)h *
                                         BigInteger.Pow(new BigInteger(denominator), j + 1);
                    table[j] = new long[axisWeights.Length][];
                    for (int row = 0; row < axisWeights.Length; ++row)
                    {
                        long[] values = axisWeights[row];
                        long[] prim = new long[powers.Length];
                        table[j][row] = prim;
                        for (int i = 0; i < values.Length - 1; ++i)
                        {
                            int x0 = i * h;
                            BigInteger cellPrefix = prefixes[row][j][i] * hPowers[j + 2];
                            BigInteger slope = (BigInteger)values[i + 1] - values[i];
                            BigInteger constant = h * (BigInteger)values[i] - x0 * slope;
                            for (int r = 0; r < h; ++r)
                            {
                                int x = x0 + r;
                                BigInteger local = (j + 2) * constant * (powers[x][j + 1] - powers[x0][j + 1]) +
                                                   (j + 1) * slope * (powers[x][j + 2] - powers[x0][j + 2]);
                                prim[x] = (long)Floor(momentScale * (cellPrefix + local), divisor);
                            }
                        }
                        int end = prim.Length - 1;
                        prim[end] = (long)Floor(momentScale * prefixes[row][j][values.Length - 1] * hPowers[j + 2], divisor);
                    }
                }
            }

            // The true integral difference, scaled by h*S, lies within h
            // of this interpolated integer. Each prefix has rounding error
            // in [0,1), hence the error of each difference is in (-1,1).
            public long TableDifference(int left, int right, int outer, int j)
            {
                int row = Math.Min(outer / h, axisWeights.Length - 2);
                int offset = outer - row * h;
                long[] below = table[j][row];
                long[] above = table[j][row + 1];
                return checked((h - offset) * (below[right] - below[left]) + offset * (above[right] - above[left]));
            }
        }
    }
}
