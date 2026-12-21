import full,extra,domain
from pathlib import Path
import struct,sys
p=full.primes()
assert 47000**6>1<<93 and 18000**7>1<<93 and 54000**6>1<<93
out=sys.stdout.buffer
sys.stdout=sys.stderr
big={q**6 for q in p if q>18000}
t=0
for (i,A,C),(j,B,D) in zip(full.domain(p),extra.domain(domain.primes()),strict=True):
    assert i==j and (A[:,:2]==B[:,:2]).all()
    assert set(D)<=set(C)
    z=sorted(set(C)-set(D))
    if not z:continue
    assert all(x in big for x in z)
    m=int(Path('extra.txt').read_text().splitlines()[i].split()[0])
    out.write(struct.pack('<III',len(A),len(z),m))
    out.write(b''.join(x.to_bytes(16,'little') for x in z))
    out.write(A[:,:2].astype('<u4').tobytes())
    t+=len(A)*len(z)
assert t==40198285
