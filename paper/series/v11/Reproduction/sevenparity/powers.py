"""Count fourth versus seventh powers covered by the n=7 CUDA domains.
Run python3 powers.py [repository root]. This is an inclusion test only.
"""
import sys
from pathlib import Path
import importlib.util
from bisect import bisect_left
from math import isqrt
root=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).resolve().parents[5]
for name in ('seven','sevenplus'):
    home=root/'new14'/name
    spec=importlib.util.spec_from_file_location('domain',home/'domain.py')
    module=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    ledger=(home/'domain.log').read_text().splitlines()
    S={(2*y)**7 for y in range(1,15001,2) if (2*y)**7<1<<102}
    raw=positive=0
    hits=set()
    for h,A,C in module.domain(module.primes()):
        assert ' '.join(map(str,module.digest(h,A,C)))==ledger[h-679]
        lo=isqrt(isqrt(module.H[h]-1))+1
        hi=isqrt(isqrt(module.H[h+1]-1))
        lo+=int(lo%2==0)
        AA=A[A[:,1]==1]
        assert len(AA)==(hi-lo)//2+1
        assert AA[0,0]==lo and AA[-1,0]==hi-int(hi%2==0)
        assert (AA[1:,0]-AA[:-1,0]==2).all() and (AA[:,2]==len(C)).all()
        for c in set(C)&S:
            hits.add(c)
            raw+=len(AA)
            x=max(lo,isqrt(isqrt(c))+1)
            x+=int(x%2==0)
            positive+=max(0,(hi-x)//2+1)
    print(name,'pure seventh powers',len(hits),'positions',raw,'A>C',positive)
