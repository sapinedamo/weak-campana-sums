"""Audit the positive records of the m=5 run by integer powers without characters."""
from math import isqrt,gcd,prod
from pathlib import Path
import sys
primes=[p for p in range(2,128) if all(p%a for a in range(2,isqrt(p)+1))]
primorial=prod(primes)
rough=[z for z in range(1,2**20,2) if gcd(z,primorial)==1]
assert len(rough)==119684
def cube(x):
    lo,hi=0,1<<34
    while lo+1<hi:
        m=(lo+hi)//2
        if m**3<=x:lo=m
        else:hi=m
    return lo**3==x
def powerful(x):
    assert 0<x<2**100
    for p in primes:
        if x%p==0:
            if x%(p*p):return False
            while x%p==0:x//=p
    for z in rough:
        if z**5>x:break
        if x%(z*z):continue
        y=x//(z*z)
        if cube(y) or (y%z==0 and isqrt(y//z)**2==y//z):return True
    return False
log=Path(sys.argv[1])if len(sys.argv)>1 else Path(__file__).with_name('even.log')
*found,last=log.read_text().splitlines()
assert last=='positions 3842266125 powerful 52 earlier subdomain 26 primitive 0'
assert len(found)==52
old=0
for line in found:
    f,*d=line.split()
    assert f=='found'
    i,a,sign,c,g=map(int,d)
    assert 680<=i<=791 and i==(a**8).bit_length()-1
    assert 2**77<=c<2**94 and a>c and c%2 and a%64==32
    assert sign in (-1,1) and gcd(a,c)==g>1 and powerful(a+sign*c)
    old+=i>=704 or c>=1<<82
assert old==26
print('All 52 returned outputs are powerful with noncoprime inputs.')
print('Earlier domain',old,'additional domain',len(found)-old)
