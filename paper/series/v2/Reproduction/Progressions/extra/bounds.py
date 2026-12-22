"""Exact checks for the two further progression steps. Keep assertions on."""
from math import isqrt

def square_pairs(d):
    # For t>s>0, (t-s)(t+s)=d gives t+s <= d, hence s < d/2.
    return [(s*s,s*s+d) for s in range(1,d//2+1) if isqrt(s*s+d)**2 == s*s+d]

for radical,h,step,small,B,factor in [(11,77,11,45000,16384,1),
                                     (6,67,12,40000,8192,1),
                                     (6,67,3,40000,8192,2)]:
    assert radical**12409 < 2**(1000*(h-34))
    assert step < 2**(h-34)
    assert small**5 > 2**h+step-1
    assert factor*B**9+B**3+2*step < 2**128
    print("v",step,"height exponent",h,"checked")

for gap,expected in [(11,[(25,36)]),(24,[(1,25),(25,49)]),
                     (3,[(1,4)]),(6,[])]:
    assert square_pairs(gap)==expected
    print("gap",gap,"squares",expected)
for n in [47,13,37,7,5]:
    assert all(n%p for p in range(2,isqrt(n)+1))
print("Exceptional third terms prime")
