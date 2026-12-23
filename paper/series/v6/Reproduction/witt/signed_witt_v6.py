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

def test(m,t,q2,scale,k,W,eta,expected):
    P0 = 2**24
    H0 = 2**32
    m0,m1,m2 = m
    dim = sum(m)+9
    g = [t-t//i for i in m[:2]]
    deg = [i*(3*i-1)//2 for i in m]
    assert all(t%i == 0 and G%2 == 0 for i,G in zip(m,g))
    assert P0*24 < H0 and P0>k and 4*4<scale
    assert 2*sum(g) <= scale and 4*q2 <= scale
    assert (g[0]*deg[0]+g[1]*deg[1])//2 < k
    assert q2*deg[2] < k
    assert scale > W > sum(g)+t*eta
    advantage = F(".029")*t*eta if m == (5,2,5) else 0
    loss = F(".029")*q2 if m == (5,5,2) else F(31,H0)
    gap = sum(g)+q2-W+advantage-loss-F(scale,k)
    assert gap > 0

    # Parity changes b_1 by at most one unit.  All estimates
    # here are uniform in p>P0, using d_i/p >= rate_i.
    rates = [F(g[0],t), F(g[1],t)+eta, F(q2,t-1)]
    assert rates[2] <= 1-F(1,m2)
    assert max(rates)+F(2,P0) < 1 and min(rates) > 0
    assert (sum(rates)-2)*P0 > 2
    W0 = t*(1+sum(rates)/2)
    assert W0+F(5*t,2*P0) <= W
    for i,m_i in enumerate(m):
        for e in range(m_i,2*m_i):
            for j in range(t+1):
                b = (t-j)*rates[i]
                ordinary = e*b+j*(e-1)
                if i < 2:
                    assert ordinary >= e*g[i]
                else:
                    # Carries cost one determinant, so j >= 1.
                    if j:
                        assert ordinary+1-e >= e*q2
                    # Carry-free terms keep Frobenius blocks.
                    assert e*(b//1)+j*(e-1) >= e*q2

    if m == (5,2,4):
        A = 20+40*eta
        assert W0-F(20,P0) > F('80.93')
        assert 22*W+13*33-17*F('20.93') < k
        assert 35*W-30*A-13*28 < k
        for j in range(t+1):
            for e in range(5,10):
                assert e*(32-F(4*j,5))+j*(e-1) >= 32*e
            if j:
                beta = A+j*(F(1,2)-eta)
                assert 22*W+13*(33+F(j,5))-17*beta < k
    elif m == (5,5,2):
        assert 35*W < k and deg[0] == max(deg)
    else:
        u,v,w = deg
        assert v == 5 and w == 35
        ordinary = u*W-(u-v)*(g[1]+t*eta)
        assert ordinary < k
        assert rates[2] <= F(4,5)
        assert ordinary+(35-u)*(F(4,5)*t+F(t,P0)) < k
        assert u*(W-2*t)+40*t < k

    lengths = top_exponent(dim,k)
    assert lengths == expected
    print(m,'t',t,'q2',q2,'height scale',scale,'k',k,'W',W,
          'eta',eta,'positive slack',gap,'a',dim,'v,y,J,top',lengths)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Use Python without -O")
    c245 = (355325,6312,4423122518654859,51973987)
    c255 = (350912,5942,4388806829550033,51962751)
    c552 = (348799,5907,4364619109729807,51954778)
    test((4,2,5),40,31,124,1865,F('80.898'),F('0'),c245)
    test((5,2,4),40,29,116,1865,F('80.935'),F('.00315'),c245)
    test((5,2,5),20,15,60,1130,F('40.9488'),F('.0054'),c255)
    test((5,5,2),15,7,48,1077,F('30.7501'),F('0'),c552)
