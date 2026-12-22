"""Reduce the full stdout of window.py to verifiable per-band records."""
from math import gcd
from pathlib import Path
import sys,hashlib,collections
if not __debug__:raise RuntimeError("assertions required")
def compact(fn):
    print("BEGIN_RECORD")
    L=set(map(int,Path('list.txt').read_text().split()))
    hashes=hashlib.sha256()
    cnt=collections.Counter()
    done=set()
    seen=set()
    finished=False
    for raw in open(fn,'rb'):
        hashes.update(raw)
        l=raw.decode('ascii').strip()
        if l.startswith(('cuda ','rough ','domain ','characters ','FINISHED ','COMPLETE ')): print(l)
        if l.startswith('prime control '):print(*l.split()[:3])
        if l.startswith('power '):
            H,r,a,b,g=map(int,l.split()[1:])
            assert 0<a<b and b in L and b.bit_length()==H+1 and a%4==b%4==r and gcd(a,b)==g>1
            assert (a,b) not in seen
            seen.add((a,b))
            cnt[H,r]+=1
        if l.startswith('COMPLETE '):
            H,r,size,hits,good,primitive=map(int,l.split()[1:7])
            assert (H,r) not in done
            if H: assert good==cnt[H,r] and primitive==0
            else: assert good and primitive
            done.add((H,r))
        if l.startswith('FINISHED '):finished=True
    assert finished and set(cnt)<=done
    print('checked',len(seen),'nonprimitive')
    print('sha256',hashes.hexdigest())
    print("END_RECORD")
for fn in sys.argv[1:]:compact(fn)
