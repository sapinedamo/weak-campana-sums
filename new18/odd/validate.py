"""Independent checks of the R18 mesh by inverting the displayed inequalities."""
from math import isqrt
from pathlib import Path
if not __debug__:
    raise ValueError("assertions must be enabled")
B=1<<96
bits=44
def ceiling(n,d):
    return (n+d-1)//d
# Pairs enclosing 2^(1/2^k) scaled by B, using directed integer roots.
lo=hi=2*B
powers=[]
for _ in range(bits):
    lo,hi=isqrt(lo*B),isqrt(hi*B)+1
    powers.append((lo,hi))
def exp2(n,d,upper=False):
    # Round the exponent to binary first, then multiply the factors.
    t=ceiling(n<<bits,d) if upper else (n<<bits)//d
    whole,frac=divmod(t,1<<bits)
    q=B
    while frac:
        k=bits-frac.bit_length()
        f=powers[k][upper]
        q=ceiling(q*f,B) if upper else q*f//B
        frac-=1<<(bits-k-1)
    if whole>=0:return q<<whole
    return ceiling(q,1<<-whole) if upper else q>>-whole
def sqrt(q):
    return isqrt(q*B)+1
def cubic(q,u,v):
    # q^3 - 3 u q >= 2 sqrt(v) for positive q. This gives an upper root.
    x=q**3-3*u*q*B
    return x>=0 and x*x>=4*v*B**5
def validate(i,row):
    y=exp2(i,128,True)
    r=exp2(-i,128,True)
    t=exp2(-i,384,True)
    w=sqrt(r)
    for e in (0,1):
        fm,lm,pm,zm=row[4*e:4*e+4]
        h=exp2(fm,6000000)
        g=exp2(lm,6000000)*45366//20000
        assert cubic(h,t,B+e*r), ('F',i,e)
        assert cubic(g,B,4*y+2*e*B), ('L',i,e)
        assert exp2(pm,2000000)>=B+2*w+sqrt(4*sqrt(ceiling(e*r*r,B)+r)+4*w), ('Psi',i,e)
        if e:
            assert exp2(zm,2000000)>=2*(sqrt(y)+sqrt(y+B)), ('Z',i,e)
        else:
            assert zm*128>=1532700*128+i*1000000
def main():
    # Lower costs in thousandths. Each rate is supplied in 1/100000.
    for p,e,r,m in [(5,5,15790,886),(7,5,6350,886),(5,6,9060,886),
                    (11,5,6313,1091),(17,5,6313,1268),(5,6,9109,1268),
                    (5,5,15656,1268)]:
        assert p**(e*r)>1<<(100*m)
    rows=Path('mesh.txt').read_text().splitlines()
    assert len(rows)==145*128+1
    for i,row in enumerate(rows):
        j,*values=map(int,row.split())
        assert j==i and len(values)==8
        validate(i,values)
    print('mesh rows',len(rows),'function bounds',8*len(rows),'cost checks',7)
if __name__=='__main__': main()
