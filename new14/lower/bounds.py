"""Cutoffs by rational powers and integer bisection. No floating point."""
from fractions import Fraction as F
def lg(x):
    n=32768
    u=x.numerator**n
    v=x.denominator**n
    b=u.bit_length()-v.bit_length()
    if (u<<max(0,-b))<(v<<max(0,b)):b-=1
    return F(b,n)
def charge(t,h):
    return F('3.7951')-F('.036509')*h-F('1.036509')*lg(t)
for H,T,P in [(880,19567,5663000),(879,13108,6266000),(878,8010,7007000),(877,4213,7972000),(876,16575,9372000)]:
    h=F(H,8)
    x=F(T,10**(7 if H==876 else 6))
    a,b=F(2),F(3)
    for _ in range(42):
        y=(a+b)/2
        if (((y**3-3*y)/2)**2-1)**2>x:b=y
        else:a=y
    y=F('4.5366')/b**2
    def logint(y,k=8):
        assert 1<=y<=2
        t=(y-1)/(y+1)
        L=2*sum(t**i/i for i in range(1,2*k,2))
        return L,L+2*t**(2*k+1)/((2*k+1)*(1-t*t))
    K=6*logint(y)[0]/logint(F(2),18)[1]
    a=F('.17954158')*h+K-F('20.710863')
    c=charge(x,h)
    print(H,x,float(a),float(c))
    assert a>0 and c<F(P,10**6)
assert 2100000>2**21
assert charge(F(11,1000),F(219,2))<21*F('.31565')
assert (1<<105)*1000>11*(1<<111)
assert 300000**48<1<<876 and 351000**48>1<<884
print('All thresholds and the radical bound verified.')

