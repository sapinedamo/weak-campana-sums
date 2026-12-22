"""Cross-check the noncube audit by an independent, small direct factor sieve.
Build audit first. Uses all integers at small height and direct prime-power marking.
"""
from math import prod
import os, re, subprocess
from fractions import Fraction as F
def run(h):
    return subprocess.check_output(['./audit',str(h)],text=True,env={**os.environ,'OMP_NUM_THREADS':'2'})
def mark(limit):
    full=bytearray([1])*(limit+1)
    cube=bytearray([1])*(limit+1)
    prime=bytearray([1])*(limit+1)
    primes=[]
    for p in range(2,limit+1):
        if prime[p]:
            primes.append(p)
            for a in range(p,limit+1,p):
                prime[a]=0
                if a%(p*p):full[a]=0
                if a%(p*p*p):cube[a]=0
    return full,cube,primes
full,cube,primes=mark(2**21)
for h in (16,19,21):
    L=1<<h
    powers=set(z**3 for z in range(2,L) if z**3<L)
    bases=[z for z in range(2,L) if cube[z] and z not in powers]
    js=[x+d for x in bases for d in (-1,1)]
    used=[p for p in primes if p**5<=L]
    sieve=[j for j in js if not any(j%p==0 and j%(p*p) for p in used[:32])]
    want=(len(bases),len(sieve),sum(all(j%p for p in used) for j in sieve),sum(full[j] for j in js))
    output=run(h)
    got=tuple(int(re.search(s+r'=(\d+)',output).group(1)) for s in ('tested','after','coprime','hits'))
    assert got==want
    print('bits',h,'noncubes, sieve, coprime, hits',want)
assert [x for x in range(2,len(cube)-1) if cube[x] and full[x+1]]==[8,12167]
assert not any(cube[x] and full[x-1] for x in range(2,len(cube)-1))
print('Small direct factor-sieve controls passed.')
