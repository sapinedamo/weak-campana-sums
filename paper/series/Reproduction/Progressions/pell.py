#!/usr/bin/env python3
"""Direct small supplementary verification for x=8t^2, x-7=z^2, x<2^69."""
import math
def powerful(n):
    p=2
    while p**5<=n:
        if not n%p:
            n//=p
            if n%p:return False
            while not n%p:n//=p
        p+=1
    r=math.isqrt(n)
    a,b=0,n+1
    while a+1<b:
        m=(a+b)//2
        if m**3<=n:a=m
        else:b=m
    return r*r==n or a**3==n
count=0
for z,t in [(1,1),(5,2)]:
    while 8*t*t<2**69:
        assert z*z+7==8*t*t
        assert not powerful(z*z+14)
        print(z,t,z*z+7)
        count+=1
        z,t=3*z+8*t,z+3*t
print('Pell candidates', count, 'hits 0')
for d,h in [(6,67),(7,69),(10,76)]:
    assert d**12409<2**(1000*(h-34))
    print(d,h, math.ceil(34+12.409*math.log2(d)))
