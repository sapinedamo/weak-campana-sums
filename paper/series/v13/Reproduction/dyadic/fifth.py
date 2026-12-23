"""Exact fifth-power differences in the short-ratio proof.
Use the check kernel of early.py, with a sparse, host-built list of pairs.
No analytic comparison or input on perfect powers in this calculation."""
from early import (np,pp,hi,I,ck,cu,c,P,S,send,queue,stat,out,run,sync,
                   get,e2,e3,f2,f3,powerful,gcd,log,hashlib,Path,control)
log('source',hashlib.sha256(Path(__file__).read_bytes()).hexdigest())
control()
L=794672
assert L**5<hi==1<<98 and (L+1)**5>=hi
# Positive d less than L, with no simple prime except possibly five.
legal=np.ones(L,dtype=bool);legal[0]=False
masks=np.zeros(L+1,dtype=np.uint32)
for j,p in enumerate(pp):
    if p>=L:break
    if j<32:masks[p::p]|=np.uint32(1<<j)
    if p==5:continue
    if p*p>=L:legal[p::p]=False
    else:
        v=legal[p*p::p*p].copy()
        legal[p::p]=False
        legal[p*p::p*p]=v
D=np.nonzero(legal)[0].astype(np.uint32)
V=np.fromiter((z for i in range(L+1) for z in ((i**5)%2**64,i**5>>64)),dtype=np.uint64)
gpu=send(V)
total=sum(L-int(d) for d in D)
log('parameters',L,len(D),total,hashlib.sha256(D).hexdigest())
count=kept=replies=0
digest=hashlib.sha256()
hits=[]
for d0 in range(0,L,4096):
    ds=D[(D>=d0)&(D<d0+4096)]
    if len(ds)==0:continue
    for b0 in range(1,L-int(ds[0])+1,4096):
        B=np.arange(b0,min(b0+4096,L+1),dtype=np.uint32)
        ok=(ds[:,None]+B[None,:]<=L)
        count+=int(np.count_nonzero(ok))
        ok&=(masks[ds,None]&masks[None,B])==0
        i,j=np.nonzero(ok)
        Q=np.asarray((j<<13)+(ds[i]-d0+j)+(1<<31),dtype=np.uint32)
        kept+=len(Q)
        for off in range(0,len(Q),400000):
            q=Q[off:off+400000];n=len(q)
            header=np.array([n,0,0],dtype=np.uint32)
            for dest,v in [(stat,header),(queue,q)]:
                ck(cu.cuMemcpyHtoD_v2(dest,P(v.ctypes.data),S(v.nbytes)))
            run('check',(n+255)//256,1,gpu,gpu,I(b0+d0),I(b0),queue,stat,out,e2,f2,e3,f3)
            sync()
            n0,w=get(stat,2,'I')
            assert n==n0 and w<=n<=400000
            if not w:continue
            rows=sorted(get(out,w,'Q'));replies+=w
            assert len(set(rows))==w
            for r in rows:
                a=r&0xffffffff;b=(r>>32)&0x7fffffff
                assert r>>63 and 1<=b<a<=L and legal[a-b] and not (masks[a]&masks[b])
                assert b0<=b<b0+4096 and d0<=a-b<d0+4096
                digest.update(r.to_bytes(8,'little'))
                if powerful(a**5-b**5):hits.append((a,b))
    if d0%131072==0:log('progress',d0,count,kept,replies,len(hits))
assert count==total and len(set(hits))==len(hits)
fail=[(a,b) for a,b in hits if gcd(a,b)==1]
for a,b in sorted(hits):print('pair',a,b)
log('COMPLETE',count,kept,replies,len(hits),len(fail),digest.hexdigest())
assert not fail
