"""Verify coverage and row addressing in the smaller batches. No CUDA imports."""
from pathlib import Path
from hashlib import sha256
import sys, numpy as np
from compact import make
if not __debug__:raise SystemExit('Enable assertions')
root=Path(sys.argv[1]).resolve() if len(sys.argv)>1 else Path(__file__).resolve().parents[5]
d=root/'new17/lower'
sys.path.insert(0,str(d))
import domain
source=(d/'fast.py').read_bytes()
modified=make(source)
assert source.split(b'def examine')[0]==modified.split(b'def examine')[0]
assert source.split(b'        Z=alloc')[1]==modified.split(b'        Z=alloc')[1]
print('compact',sha256(modified).hexdigest())
master={int(r[1]):r for row in (d/'pure.log').read_text().splitlines() if (r:=row.split())[0]=='domain'}
groups=domain.packets()
for tag in range(112,118):
    M,rows=domain.pack(tag,groups[tag])
    ref=master[tag]
    assert (M,len(rows),sha256(rows).hexdigest())==(450,int(ref[3]),ref[5])
    counts=(rows[:,9].astype('int64')-rows[:,8]+449)//450
    assert counts.min()>0 and counts.max()<=1<<25
    prefix=np.cumsum(counts)
    total=batches=parts=widest=maxids=0
    for lo in range(0,len(rows),8192):
        hi=min(lo+8192,len(rows))
        parts+=1
        # Treat C as a single 16-byte string, independently of the GPU integer format.
        vals=rows[lo:hi,:4].copy().view('V16').ravel()
        keys=list(map(bytes,vals))
        lut={a:i for i,a in enumerate(dict.fromkeys(keys))}
        by_index=list(lut)
        assert 0<len(lut)<=512
        maxids=max(maxids,len(lut))
        local=[lut[q] for q in keys]
        a=lo
        while a<hi:
            e=min(hi,int(np.searchsorted(prefix,total+(1<<25),side='right')))
            assert a<e
            width=sum(map(int,counts[a:e]))
            assert width<=1<<25 and (e==hi or width+int(counts[e])>1<<25)
            assert total+width==prefix[e-1]
            assert [by_index[q] for q in local[a-lo:e-lo]]==keys[a-lo:e-lo]
            slots=int(((counts[a:e]+255)//256).sum())*256
            assert width<=slots<width+256*(e-a) and slots<2**32
            widest=max(widest,slots)
            total+=width
            a=e
            batches+=1
    assert total==int(ref[4])
    print(tag,'rows',len(rows),'tiles',parts,'max ids',maxids,'batches',batches,'max slots',widest,'positions',total)
