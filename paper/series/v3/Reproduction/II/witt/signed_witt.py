"""Exact parameter certificate for the signed Campana/Witt calculation.
Python 3.10+. Standard library. Does not verify the underlying vanishing theorem.
"""
from fractions import Fraction as F
from math import isqrt

def logint(y):
    assert 1 <= y <= 2
    z = (y-F(1))/(y+1)
    lo = 2*sum(z**(2*h+1)/(2*h+1) for h in range(24))
    return lo, lo+2*z**49/(49*(1-z*z))

def top_exponent(dim,k):
    # Pineda Montoya, Witt_ABC_Lean 61a7dd962dd6, RefinedCost.groupedCost
    c = 5*dim
    root = 2*isqrt((6*2*c).bit_length()) + 3
    assert root == 9
    x = 2*(1000*k**8)+2
    v = (x**(36*c+30)).bit_length()
    y = (128*(2**3)*root**2*(2*c)**4*x**64).bit_length()
    ba = 2+12*root**2*c+2*c*y
    bm = v+1+2*ba
    bl = (84*2+94+2000)*530*(200*(7+3*bm)+800)
    J = 2*(14+8*k.bit_length()+bl+1+v+1)+1
    d = (J+1).bit_length()-1
    l,u = logint(F(J+1,2**d))
    r,s = logint(2)
    top = (d+u/r)*10**6//1+1
    assert (d+l/s)*10**6 > top-1
    return v,y,J,top

def test(row,t,scale,k,W,dim,expected):
    assert dim == sum(row)+9
    g = lambda m: t-t//m
    deg = lambda m: m*(3*m-1)//2
    assert all(t%m == 0 and g(m)%2 == 0 for m in row)
    assert sum(g(m) for m in row) == 2*t+2
    assert (W-2*t-1)+F(scale,k)+F(32,4096) < F(1,9)
    assert W >= 2*t+1+F(5*t,2*4096)
    if row==(2,4,5):
        assert 22*W + 13*(32+F(40,4096)) - 17*g(2) <= k
        assert 22*(W-2*t)+40*t<=k
        for j in range(t+1):
            assert 22*W+13*(33+F(j,5))-17*(20+F(j,2))<=k
            for e in range(5,10):
                assert e*(32-F(4*j,5))+j*(e-1)>=32*e
    else:
        assert 35*W-g(2)*30 <= k
        assert 35*(W-2*t)+40*t<=k
    def orders(p,m):
        d = [p-p//v for v in m]
        s = sum(d)
        d[1] += (s+1)%2
        return d,p+s//2
    for x,y in [(row[1],row[2]),(row[2],row[1])]:
        m=(x,2,y)
        assert (g(x)+g(2))*2 <= scale and g(y)*4 <= scale
        assert (g(x)*deg(x)+g(2)*5)//2<=k
        assert (g(y)-1)*deg(y)+y <= k
        for p in range(4097,4097+t):
            d,D = orders(p,m)
            dt,Dt = orders(p+t,m)
            assert Dt == D+2*t+1 and dt == [a+g(b) for a,b in zip(d,m)]
            assert all(0<=u<=p and t*u>=g(b)*p for u,b in zip(d,m))
            assert 2*p < D and 2*D+1==2*p+sum(d)
            assert t*(D+1)<=W*p
            # At each j check the low-jet estimate at h=p-1, the worst
            # carry order. The carry-free estimate uses Frobenius blocks.
            for i,q in enumerate(m):
                for e in range(q,2*q):
                    for j in range(t+1):
                        b=(t-j)*d[i]
                        ordinary = e*b + j*p*(e-1)
                        assert ordinary >= e*p*g(q)
                        if i==2:
                            need=p*((g(q)-1)*e+1)
                            assert ordinary+p-e*(p-1)>=need
                            assert e*p*(b//p)+j*p*(e-1)>=need
    val=top_exponent(dim,k)
    assert val==expected
    print('row',row,'t',t,'scale',scale,'k',k,'W',W,'dim',dim,
          'v,y,J,millionths',val)

if __name__=='__main__':
    assert __debug__
    assert top_exponent(20,2447)==(366704,6513,4555158725005633,52016423)
    print('baseline 245',top_exponent(20,2447))
    test((2,4,5),40,128,1872,F('81.025'),20,(355482,6315,4425074742279173,51974624))
    test((2,5,5),20,64,1136,F('41.013'),21,(351144,5946,4391557493934497,51963655))
