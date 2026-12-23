"""Integer certificate for the discarded set of multiplicative orders."""
from math import isqrt, prod
if not __debug__: raise RuntimeError("enable assertions")
k = 30000
primes = [n for n in range(2,k+1) if all(n%d for d in range(2,isqrt(n)+1))]
num = prod(primes)
den = prod(p-1 for p in primes)
assert 5*num < 92*den
assert 21 * 9 * 1840**k * 10**1700 < 2099**k
print('k',k,'primes',len(primes),'Euler product < 92/5')
print('21 * 9 * (1840/2099)^k < 10^(-1700)')
