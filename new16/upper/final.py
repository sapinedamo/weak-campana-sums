"""Intersect the verified projection and the endpoint restrictions. Run in new16/upper."""
from bounds import *
from pathlib import Path
import hashlib,csv,gzip,sys
from collections import Counter
if not __debug__:raise RuntimeError("assertions required")
D=65536
def reverse(k,j,three):
    m=F('15.82841' if k==2 else '21.12578')
    x=bound(m-(F('1.85118') if three else 0),F('2.12610'),F('.232274'),j,int(k>0))[0]
    return x if three else min(x,caps(k,j)[0])
def endpoints(k,B,h):
    high=[]
    for three in (False,True):
        a,b=0,16*D
        while a+1<b:
            j=(a+b)//2
            if reverse(k,j,three)<h:a=j
            else:b=j
        t=ceil(1000*(max(h,reverse(k,b,three))-F(b,D)))
        assert t>(100000 if k==2 else 116000)
        l=0;r=1<<121
        while l+1<r:
            i=(l+r)//2
            if i**1000<1<<t:l=i
            else:r=i
        print('cap',k,int(three),b,t,r)
        high.append(r)
    a,b=0,D*16
    while a+1<b:
        j=(a+b)//2
        if reverse(k,j,False)-F(j,D)<B:a=j
        else:b=j
    u=F(a,D)
    if a:assert reverse(k,a,False)-u<B
    if not k:u=max(u,F('.054953')*B-F('1.560274'))
    print('lower',k,B,a,(1000*(B+u))//1)
    return high
def main():
    cap=[endpoints(k,B,h) for k,B,h in [(0,93,F('127.5')),(1,93,F('127.5')),(2,100,F('118.5'))]]
    inp=gzip.decompress(Path('../seven/projected.csv.gz').read_bytes())
    assert hashlib.sha256(inp).hexdigest()=='be2c4c90615452394d12b2cc4cfb19ffce4de10e8b32350fb9f73ed7823d51c6'
    out=[inp.decode().splitlines()[0]]
    values=[];strata={}
    for row in list(csv.reader(inp.decode().splitlines()))[1:]:
        C,w,*prev=map(int,row)
        f=[flag if (1<<(100 if k==2 else 93))<=C<cap[k][C%3==0] else 0 for k,flag in enumerate(prev)]
        if not any(f):continue
        assert f[2]<=f[1]
        if f[2]:assert f[2]==w==1
        values.append((C,w,*f))
        out.append(','.join(map(str,values[-1])))
        b=C.bit_length()-1
        q=strata.setdefault(b,Counter())
        q['all']+=1;q['both']+=bool(f[0] and f[1]);q['tri']+=C%3==0
        for k,z in enumerate(f):q[k,z]+=1
    for k in (2,3,4):
        L=[r for r in values if r[k]]
        print('status',k,len(L),sum(r[k]==1 for r in L),sum(r[k]==2 for r in L),len(set(r[1] for r in L)),min(L)[0],max(L)[0],sum(r[0]%3==0 for r in L))
    assert sorted(set(r[0]for r in values))==[r[0] for r in values]
    print('union intersection distinct_multipliers',len(values),sum(bool(r[2] and r[3]) for r in values),len(set(r[1]for r in values)))
    v=('\n'.join(out)+'\n').encode()
    print('sha256',hashlib.sha256(v).hexdigest())
    if '--emit' in sys.argv:
        Path('before_pure.csv.gz').write_bytes(gzip.compress(v,mtime=0))
if __name__=='__main__':main()
