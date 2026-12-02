"""Check the pure blocks of the fixed 127/128 certificate using Python integers."""

from fractions import Fraction
from itertools import accumulate
import json
from pathlib import Path
import sys


def ceil(a, b):
    return -((-a)//b)


def prefix(values):
    return list(accumulate(values, initial=0))


def verify_gap(mesh, lower, gap, cutoff, iterations):
    R, Q, W = 2**20, 2**14, 2**23
    end = mesh-gap
    depths = range(lower, end)
    T = [min(i+1, end-i) for i in depths]
    u = [i*(i+gap) for i in depths]
    beta = ([Q]*len(T) if cutoff is None else
            [ceil(Q*max(0,cutoff**2-i**2),cutoff**2) for i in depths])
    active = [i for i, value in enumerate(beta) if value>0]
    if not active:
        return
    w = [W if t else 0 for t in beta]
    for _ in range(iterations):
        x = [ceil(R*v,e) for v,e in zip(w,u)]
        wx = [a*b for a,b in zip(beta,x)]
        X = prefix(x)
        TX = prefix(a*b for a,b in zip(T,x))
        B = prefix(wx)
        TB = prefix(a*b for a,b in zip(T,wx))
        values = []
        for j,t in enumerate(T):
            # In the central interval T_i >= t. Before and after that
            # interval the raw minimum is T_i. Split independently at i=j.
            first=max(0,t-1-lower)
            last=end-t+1-lower
            split=j+1
            l,r=min(first,split),min(last,split)
            left=TX[split]+t*(X[r]-X[l])-(TX[r]-TX[l])
            l,r=max(first,split),max(last,split)
            right=TB[-1]-TB[split]+t*(B[r]-B[l])-(TB[r]-TB[l])
            values.append(beta[j]*left+right)
        if all(v*256 <= 255*R*Q*a for v,a in zip(values,w)):
            return
        proposal = [ceil(v,R*Q) for v in values]
        high = max(proposal)
        w = [max(1,ceil(v*W,high)) if keep else 0 for v,keep in zip(proposal,beta)]
    raise ArithmeticError(f"Pure certificate failed for gap {gap}/{mesh}.")


def run(path):
    p=json.loads(path.read_text(encoding="utf-8"))
    mesh=p["mesh"]
    minimum=mesh*Fraction(p["minimum"])
    if (p["cap"]!="255/256" or Fraction(p["minimum"])!=Fraction(1,128)
        or minimum.denominator!=1 or len(p["cutoffs"])!=len(p["offsets"])
        or p["offsets"][0]!=0 or p["cutoffs"][-1] is not None):
        raise ValueError("Unexpected certificate parameters.")
    if not all(a<b for a,b in zip(p["offsets"],p["offsets"][1:])):
        raise ValueError("The gap breakpoints must increase.")
    for gap,cutoff in zip(p["offsets"],p["cutoffs"]):
        if not (0<=gap<mesh-minimum) or cutoff is not None and cutoff<=0:
            raise ValueError("Invalid gap or depth cutoff.")
        verify_gap(mesh,int(minimum),gap,cutoff,p["iterations"])
    print("Verified",len(p["offsets"]),"pure interval bounds at level 255/256.")


if __name__=="__main__":
    run(Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).with_name("profile.json"))
