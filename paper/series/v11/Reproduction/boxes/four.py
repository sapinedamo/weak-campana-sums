"""Integer intervals for the Gaussian comparison at eight and the preliminary bands at seven."""
from domains import B,root,up,logup,cuts
from bisect import bisect_right
from functools import lru_cache
from array import array
import hashlib
from pathlib import Path
@lru_cache(None)
def cell(g):
    r=up((B**8)>>max(0,g-1),8)
    x=up((B**8)<<(g+1),8)
    s=up(B*r,2);t=up(r*r+B*r,2)
    v=logup(B+2*s+up(4*B*(t+s),2),2)
    w=logup(2*(up(B*x,2)+up(B*(B+x),2)),2)
    return v,w
def plan():
    rows=[]
    for i in range(62*8,97*8):
        for j in range(i+1):
            p,f=cell(i-j)
            if 8880*i<8*(337300+p) and 8880*j<8*(48000+f):rows.append((i,j))
    return rows
def group(k,h,idx,bins,full,pack):
    cut=cuts(h,8)
    parts={i:array('Q') for i in bins}
    lo=min(bins)//8
    for x,b,_ in full(k,h,[0]+list(range(k,h)),'-',lo):
        i=bisect_right(cut,x)-1
        if i in bins:parts[i].extend((x&((1<<64)-1),x>>64,b))
    A=array('Q')
    for i in sorted(bins):
        a=len(A)//3;A.extend(parts.pop(i));idx[i]=(a,len(A)//3)
    return A
def do(full,pack,visit,what):
    print('domain code',hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),flush=True)
    def rows(k,h,m,l):return pack((x,b) for x,b,_ in full(k,h,m,'-',l))
    def allpairs(name,A,C,kind):visit(name,A,C,[(0,len(A)//3,0,len(C)//3)],kind)
    if 'eight' in what:
        allpairs('eight-low',rows(4,62,[0]+list(range(4,62)),0),rows(8,62,[0]+list(range(8,62)),0),0)
        r=plan();L={};R={}
        h=max(i for i,j in r)//8+1
        print('bins',h,len(r),flush=True)
        A=group(4,h,L,{i for i,j in r},full,pack)
        C=group(8,h,R,{j for i,j in r},full,pack)
        rect=[(*L[i],*R[j]) for i,j in r if L[i][0]<L[i][1] and R[j][0]<R[j][1]]
        visit('eight-high',A,C,rect,1)
        del A,C
    if 'seven' in what:
        for m,n in [(0,0),(0,7),(5,0)]:
            allpairs('seven-'+str(m)+str(n),rows(4,85,[m],83),rows(7,85,[n],0),1)
if __name__=='__main__':
    import sys
    rows=plan()
    print('max bin, count, endpoints',max(i for i,j in rows),len(rows),cell(0),cell(1),flush=True)
    if 'eight' in sys.argv or 'seven' in sys.argv:
        from sweep import full,pack,visit,small
        small();do(full,pack,visit,sys.argv)
