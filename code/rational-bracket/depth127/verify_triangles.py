"""Run the exact chamber/Bernstein test on a supplied integer Schur weight."""

import argparse
from array import array
from fractions import Fraction
import json
import os
from pathlib import Path
import struct
import subprocess
import sys
from tempfile import TemporaryDirectory

from bernstein_geometry import chamber_mesh, conversion


def integer(q):
    assert q.denominator==1
    return int(q)


def prepare(path, profile, weight_file):
    h=weight_file["mesh"]
    c=Fraction(profile["minimum"])
    scale=profile["mesh"]
    gaps=[Fraction(g,scale) for g in profile["offsets"]]
    Ds=[None if k is None else Fraction(k,scale) for k in profile["cutoffs"]]
    assert gaps[0]==0 and all(a<b for a,b in zip(gaps,gaps[1:]))
    k=2
    M=chamber_mesh(h,c,gaps,Ds)
    Q=2*M*(k+4)
    values=weight_file["weights"]
    assert Fraction(weight_file["band"])==c
    assert len(values) in (h+1,int((1-c)*h)+1)
    assert all(len(row)==2*h+1 for row in values)
    if len(values)<h+1:
        assert h*(1-c)==len(values)-1
        values=values+[values[-1]]*(h+1-len(values))
    nodes,t,inverse=conversion(k+4)
    def ints(out,seq):
        out.write(struct.pack("<"+str(len(seq))+"i",*seq))
    with path.open("wb") as output:
        ints(output,[h,M,Q,integer(2*c*Q),k,len(gaps)])
        ints(output,[integer(2*g*Q) for g in gaps])
        ints(output,[0 if d is None else integer(2*d*Q) for d in Ds])
        for row in values:
            data=array("q",row)
            if sys.byteorder!="little": data.byteswap()
            output.write(data.tobytes())
        ints(output,[t])
        for node in nodes: ints(output,node)
        for row in inverse: ints(output,row)
    return M


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("profile",type=Path)
    parser.add_argument("weights",type=Path)
    parser.add_argument("--jobs",type=int,default=4)
    parser.add_argument("--strips",type=int,nargs=2)
    parser.add_argument("--normalized", action="store_true",
                        help="also compute a multiplier bound from each metric coefficient")
    args=parser.parse_args()
    source=Path(__file__).resolve().parent
    with TemporaryDirectory() as td:
        tmp=Path(td)
        filename=tmp/"input.bin"
        M=prepare(filename,json.loads(args.profile.read_text("utf-8-sig")),
                  json.loads(args.weights.read_text("utf-8-sig")))
        print("Chamber denominator",2*M,flush=True)
        compiler=Path(os.environ["WINDIR"])/"Microsoft.NET/Framework64/v4.0.30319/csc.exe"
        exe=tmp/"verify_triangles.exe"
        verifier = "VerifyNormalizedTriangles.cs" if args.normalized else "VerifyTriangles.cs"
        subprocess.run([str(compiler),"/nologo","/optimize+","/r:System.Numerics.dll",
                        "/out:"+str(exe),str(source/"ExactMixedRows.cs"),str(source/verifier)],check=True)
        command=[str(exe),str(filename),str(args.jobs)]
        if args.strips: command.extend(map(str,args.strips))
        subprocess.run(command,check=True)
