"""Disjoint final searches when X and Y are both nonunits."""
from pathlib import Path
import sys
def sixthpower(x):
    # The arguments are products of primes of order >=5.
    a=1
    while a**6<x:a*=2
    b=a//2
    while a-b>1:
        k=(a+b)//2
        if k**6<x:b=k
        else:a=k
    return a**6==x
def primebase(x):
    p=3
    while p**5<=x and x%p:p+=2
    assert x%p==0
    while x%p==0:x//=p
    return x==1
with open('multiple.txt','w') as f,open('higher.txt','w') as g:
    for line in sys.stdin:
        s,X,Y,*t=line.split()
        x,y=int(X),int(Y)
        if y>=500000 or x==1 or y==1:continue
        if x*y%3 and not sixthpower(x):continue
        if not primebase(x):f.write(line)
        elif not sixthpower(x):g.write(line)
