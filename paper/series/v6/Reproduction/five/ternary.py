"""Ternary order-five classification. Run python3 ternary.py REPO_ROOT.
Requires new18/five/refine.py, new17/large and the V5 factor list.
"""
import sys
import csv
from pathlib import Path

sys.dont_write_bytecode = True
if not __debug__:
    raise RuntimeError("Run without -O")
root = Path(sys.argv[1]).resolve()
sys.path.insert(0, str(root / "new18" / "five"))
from refine import F, HERE, M, ORD, clip_integral, gain, ln, profile, feasible, stat, factors

# Normalized long weights, in units of 1/1000.
long_weights = (159,159,160,189,159,184,180,163,193)


def adjust(row, long_weight):
    ai, bi, _, *ws = map(int,row)
    a,b = F(ai,1000), F(bi,1000)
    R = F(4,5)+1/a-1/b
    r = max(F(1), b/3)
    assert 1 <= r <= a <= F(5,3)
    s,q,c,w,o,t = profile(row)
    eta = F(12,8)*(1 - 1/min(F(5,4), b/2))/R
    c -= (M*eta)//1

    def score(i,z,new=False):
        H = F(i+1)
        S = ln(2)/2 + (2*i-1)*ln(3)/4
        g = H*gain(F(5),a,b,z,S,H)
        x = H*z
        bonus = clip_integral(F(1),r,H+1,-3*x,F(1))
        bonus += clip_integral(r,a,H,-3*x,F(1))
        if new:
            assert i == 1 and 5*x < 2
            bonus += clip_integral(a,F(5,3),H,-3*x,H)
        elif i == 0:
            bonus += 1/a-F(3,5)
        else:
            bonus += clip_integral(a,F(5,3),-3*F(i),3*x,F(1))
        return g+bonus/(3*R)

    old = [score(i,F(ws[2*len(ORD)+i],100000)) for i in [0,1]]
    long = score(1,F(long_weight,1000),True)
    out = []
    for extra in (0,1):
        short = (2*(1-1/r)+(1/r-1/a)+(1+extra)*(1/a-F(3,5)))/(3*R)
        improvement = 6*(long.lo-old[1].hi + max(F(0),short-old[0].hi))
        assert improvement > 0
        T = dict(t)
        T[5] += (M*improvement)//1
        out.append((s,q,c,w,o,T))
    print(ai,bi,long_weight,t[5],out[0][-1][5],out[1][-1][5])
    return out


def corrected():
    with open(HERE / "weights.csv") as stream:
        weights = list(csv.reader(stream))
    assert len(weights) == len(long_weights)
    pairs = [adjust(row,z) for row,z in zip(weights,long_weights)]
    return tuple(zip(*pairs))


def main():
    print("1000a 1000b 1000z old_T5 plus_T5 minus_T5")
    choices = corrected()
    with open(root / "paper" / "series" / "v5" / "Reproduction" / "search" / "newremaining.csv") as f:
        lines = csv.reader(f)
        next(lines)
        rows = [(side,*map(int,rest)) for side,*rest in lines]
    assert len(rows) == 2566
    for side in "CA":
        initial = [r for r in rows if r[0] == side and (r[1]*r[2])%3]
        print(side,"both exceptional factors prime to three",len(initial))
        for name, profiles in zip(["+1","-1"],choices):
            selected = [r for r in initial if feasible(r,profiles,F("144.06"),F("148.75"),True)]
            print(side,name,stat(selected))
            both = [(factors(x), factors(y)) for s,x,y,m,n in selected if x>1 and y>1]
            assert all(len(X)==len(Y)==1 and X[0][1]==6 for X,Y in both)
            if side == "A":
                assert both == ([([(7,6)],[(5,5)])] if name=="+1" else [])
            else:
                maxima = {}
                for X,Y in both:
                    maxima[Y[0]] = max(maxima.get(Y[0],0),X[0][0])
                expected = {(5,5):71,(5,6):41,(5,7):19,(5,8):7,
                            (7,6):17,(7,7):5,(11,6):5} if name=="+1" else {
                            (5,5):47,(5,6):29,(5,7):13,(7,6):11}
                assert maxima == expected
                print("maximum sixth-power prime by Y", sorted(maxima.items()))
            print("both exceptional factors > 1", len(both))


if __name__ == "__main__":
    main()
