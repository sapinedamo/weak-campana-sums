"""Finite covering rectangles by directed integer arithmetic."""
from bisect import bisect_right
from math import isqrt
from functools import lru_cache
from array import array
from pathlib import Path
import hashlib
if not __debug__:raise RuntimeError('enable assertions')
B=1<<192
def root(x,n):
    if x==0:return 0
    a=1<<((x.bit_length()+n-1)//n)
    while True:
        b=((n-1)*a+x//a**(n-1))//n
        if b>=a:
            assert a**n<=x<(a+1)**n
            return a
        a=b
def up(x,n):return root(x-1,n)+1 if x else 0
def logup(x,m):
    e=0
    while x>=2*B:x=(x+1)//2;e+=1
    assert x>=B
    for i in range(40):
        x=(x*x+B-1)//B;e*=2
        while x>=2*B:x=(x+1)//2;e+=1
    return ((e+1)*m*100000+(1<<40)-1)>>40
def cub(x):return up(x*B**2,3)
def fifth(x):return up(x*x*B**3,5)
@lru_cache(None)
def real(g):
    z=up((B**16)>>g,16)
    s=up((B+z)*B,2);t=isqrt((B-z)*B);r=isqrt(z*B)
    return (logup(cub(s+B)+cub(s-B),6),logup(cub(s+r+1)+cub(s-r),6),
            logup(fifth(s+B)+fifth(s-B),5),logup(fifth(B+t+1)+fifth(B-t),5))
@lru_cache(None)
def cuts(h,m):return [up(1<<i,m) for i in range(h*m)]
def makeplan(forward,h,V,b,kind):
    plan=[]
    if forward:
        for i in range(77*8,h*8):
            for j in range(i,-1,-1):
                w=(800*V+8*real(2*max(0,i-j-1))[0]-8460*i)//8250
                if w<0:break
                plan.append((i,j,w,8*h))
    else:
        for j in range(77*16,h*16):
            for i in range(j-161,j+1):
                _,hp,ps,pd=real(max(0,j-i-1))
                H,P=(118500,pd) if kind==2 else (hp,ps)
                u=(16*(100*V+H)+100000*(j-i+1)-8460*i)//8250
                v=(16*(190200+P-100*b)-5606*j)//3900
                if min(u,v)>=0:plan.append((i,j,u,v))
    return plan
def group(full,pack,k,h,dy,forward,plan):
    step=8 if forward else 16
    lo=77 if k==5 and forward or k==6 and not forward else 0 if forward else 66
    cut=cuts(h,step)
    lim=[-1]*len(cut);col=k-5
    for row in plan:lim[row[col]]=max(lim[row[col]],row[col+2])
    lim=[0 if i<0 else cut[i+1] if i+1<len(cut) else 1<<h for i in lim]
    data={}
    for x,b,z in full(k,h,dy,'f' if forward else 'r',lo):
        i=bisect_right(cut,x)-1
        if z>=lim[i]:continue
        j=bisect_right(cut,z)-1
        data.setdefault(i,{}).setdefault(j,[]).append((x,b))
    result=array('Q');idx={}
    for i in sorted(data):
        a=data.pop(i);start=len(result)//3
        w=sorted(a);offset=[start]
        for j in w:
            result.extend(pack(a.pop(j)));offset.append(len(result)//3)
        idx[i]=(w,offset)
    def prefix(i,u):
        if i not in idx:return 0,0
        w,v=idx[i];return v[0],v[bisect_right(w,u)]
    return result,prefix
def cases():
    yield 'F5',1,90,[5],[0],1207,0
    yield 'F7',1,78,[7],[0],153,0
    yield 'F9',1,94,[9],[0],1540,0
    yield 'Fe',1,87,[6,8]+list(range(10,87)),[0],941,0
    yield 'Fc',1,84,[0],list(range(6,84)),729,0
    yield 'F0',1,97,[0],[0],1793,0
    yield 'D0',2,90,[0],[0],1793,159
    yield 'D5',2,90,[5],[0],1207,197
    yield 'S6',3,99,[6],[0],941,1098
    yield 'S7',3,99,[7],[0],153,2000
    yield 'S9',3,99,[9],[0],1540,2000
    yield 'Se',3,99,[8]+list(range(10,99)),[0],941,2000
    yield 'Sc7',3,99,[0],[7],729,968
    yield 'Sc9',3,99,[0],[9],-360,1787
    yield 'S5',3,112,[5],[0],1207,197
    yield 'S0',3,112,[0],[0],1793,159
def upper(full,pack,visit,argv):
    print('domain code',hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),flush=True)
    names={x[0] for x in cases()}.intersection(argv)
    for label,kind,h,M,N,V,b in cases():
        if names and label not in names:continue
        print('preparing',label,flush=True)
        plan=makeplan(kind==1,h,V,b,kind)
        A,left=group(full,pack,5,h,M,kind==1,plan)
        C,right=group(full,pack,6,h,N,kind==1,plan)
        R=[]
        for i,j,u,v in plan:
            a,c=left(i,u);d,e=right(j,v)
            if a<c and d<e:R.append((a,c,d,e))
        if R:visit(label,A,C,R,kind)
        else:print('empty',label,flush=True)
        del A,C
if __name__=='__main__':
    for m,n,V,b,s,t in [(0,0,1793,159,89,112),(5,0,1207,197,86,109),(6,0,941,1098,74,99),(7,0,153,2000,60,86),(8,0,1541,2000,66,95),(0,6,-1059,2370,51,76),(0,7,729,968,75,99),(0,9,-360,1787,61,85)]:
        for sign,cap in [(-1,s),(1,t)]:
            for g in range(160):
                _,hp,ps,pd=real(g)
                H,P=(118500,pd) if sign<0 else (hp,ps)
                assert 190200-b*100+P<5606*cap or 108460*(g+1)+16*(V*100+H)<16*8460*cap
        print(m,n,s,t,'PASS')
    for name,kind,h,M,N,V,b in cases():
        if kind==1:assert V*100+636900<8460*h
    print('real endpoints',real(0),real(160))
