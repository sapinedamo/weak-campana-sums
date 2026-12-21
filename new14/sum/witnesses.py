"""Predict a subset of nonprimitive records without the CUDA or character tables."""
from math import gcd,isqrt
from pathlib import Path
from ast import literal_eval
from independent import rates, yvalues
assert __debug__
def icbrt(n):
    l,h=0,1<<((n.bit_length()+2)//3)
    while l+1<h:
        m=(l+h)//2
        if m**3<=n:l=m
        else:h=m
    return l
def powerful(n):
    # Every remaining prime in a powerful n has exponent at least two.
    assert n<149**5
    for p in range(3,149,2):
        if n%p:continue
        n//=p
        if n%p:return False
        while n%p==0:n//=p
    return isqrt(n)**2==n or icbrt(n)**3==n
def predictions():
    Y=yvalues()
    records=[];count=0
    for i,_,t,B in rates:
        L=Y[i][0]*t//100000
        H=Y[i][-1]
        lo=isqrt(isqrt(L//32))+1
        hi=isqrt(isqrt((H-1)//32))
        for c in Y[i]:
            y=isqrt(icbrt(c))
            assert y**6==c
            for z in range(1,hi//y+1,2):
                x=y*z
                if x<lo or (1+32*x**4)%9 in (3,6):continue
                count+=1
                n=y*y+32*z**4
                while (v:=gcd(n,y))>1:n//=v
                assert n%2==1
                if powerful(n):records.append((i,x,1,c))
    print('q=1, x divisible by y, positions',count,'powerful',len(records))
    for t in records:print(*t)
    return sorted(records)
if __name__=='__main__':
    exp=predictions()
    if Path('scan.log').exists():
        got=[]
        for line in Path('scan.log').read_text().splitlines():
            if line.startswith('window '):i=int(line.split()[1])
            if line.startswith('records '):
                for x,q,c in literal_eval(line.split(' ',5)[-1].rsplit(' ',1)[0]):
                    y=isqrt(icbrt(c))
                    if q==1 and x%y==0:got.append((i,x,q,c))
        assert sorted(got)==exp
        print('Independent subset agrees with the GPU records.')
