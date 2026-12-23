"""Partition the outward signed windows. Inputs are ordered first by even side, then by Y and X."""
import sys
assert __debug__
def sixth(x):
    a=1
    while a**6<x:a*=2
    b=a//2
    while a-b>1:
        c=(a+b)//2
        if c**6>=x:a=c
        else:b=c
    return a**6==x
with open('tail.txt','w') as f,open('mixed.txt','w') as g:
    for line in sys.stdin:
        s,X,Y,*data=line.split()
        x=int(X);y=int(Y)
        assert y>1 and x%729!=0
        if y>=500000:f.write(line)
        elif x*y%3 and not sixth(x):g.write(line)
