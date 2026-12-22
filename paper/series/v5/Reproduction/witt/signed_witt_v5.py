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

def test(m0, m2, t, scale, k, W, eta, expected):
    P0 = 2**24
    H0 = 2**32
    m = [m0, 2, m2]
    dim = sum(m)+9
    g = [t-t//q for q in m]
    deg = [q*(3*q-1)//2 for q in m]
    assert all(t%q == 0 and G%2 == 0 for q,G in zip(m,g))
    assert sum(g) == 2*t+2
    assert P0*24 < H0 and P0 > k and 4*4 < scale
    assert 2*(g[0]+g[1]) <= scale
    assert 4*(g[2]-1+F(1,m2)) <= scale
    assert (g[0]*deg[0]+g[1]*deg[1])//2 <= k
    assert (g[2]-1)*deg[2]+m2 <= k
    assert W < scale and W > g[0]+g[1]
    gap = F(1, 2*m2-1)-(W-2*t-1)-F(32,H0)-F(scale,k)
    assert gap > 0

    # The b_i differ from p*rate_i by a number in [0,1);
    # parity can increase d_1 by at most one more unit.
    rates = [F(g[0],t), F(1,2)+eta, F(g[2],t)]
    assert max(rates)+F(2,P0) < 1
    assert min(rates) > 0 and sum(rates) == 2+F(2,t)+eta
    assert (sum(rates)-2)*P0 > 2
    assert t*(1+sum(rates)/2)+F(5*t,2*P0) <= W
    # Write d_i/p >= rate_i. Check bounds on both jet types for
    # every exponent and number of determinant terms at once.
    for i,q in enumerate(m):
        for e in range(q,2*q):
            for j in range(t+1):
                b = (t-j)*rates[i]
                ordinary = e*b + j*(e-1)
                assert ordinary >= e*g[i]
                if i == 2:
                    need = (g[i]-1)*e+1
                    assert ordinary+1-e >= need
                    assert e*(b//1)+j*(e-1) >= need

    if (m0,m2) == (5,4):
        A = 20+40*eta
        assert 81+20*eta-F(20,P0) > 81
        # j=0 and q<=27, then j=0 and q>=28.
        assert 22*W+13*33-17*21 < k
        assert 35*W-30*A-13*28 < k
        for j in range(t+1):
            for e in range(5,10):
                assert e*(32-F(4*j,5))+j*(e-1) >= 32*e
            if j:
                beta = A+j*(F(1,2)-eta)
                assert 22*W+13*(33+F(j,5))-17*beta < k
    else:
        u = deg[0]
        ordinary = u*W-(u-5)*(g[1]+t*eta)
        assert ordinary < k
        assert ordinary+(35-u)*(g[2]+F(t,P0)) < k
        assert u*(W-2*t)+40*t < k

    lengths = top_exponent(dim,k)
    assert lengths == expected
    print((m0,m2),'t', t, 'height scale', scale, 'k', k, 'W', W,
          'eta', eta, 'positive slack', gap, 'a', dim, 'v,y,J,top', lengths)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Use Python without -O")
    c245 = (355414,6314,4424401462503037,51974404)
    c255 = (351067,5945,4390842493830343,51963420)
    test(4,5,40,128,1869,F('81.001'),F('0'),c245)
    test(5,4,40,117,1869,F('81.08011'),F('.004005'),c245)
    test(5,5,20,64,1134,F('41.0441'),F('.0044'),c255)
