"""Reconcile integer domains and search rows. Keep Python assertions enabled."""
from pathlib import Path
from collections import Counter
assert __debug__
domains=set()
totals=Counter()
for name in ['tail','mixed','multiple','higher']:
    def read(ext):
        return [x.split() for x in Path(name+'.'+ext).read_text().splitlines()]
    window=Counter(tuple(row[:3]) for row in read('txt'))
    log=read('out')
    assert len(window)==len(log)
    cols=[0]*5
    for l,r in zip(log,read('control'),strict=True):
        assert l[:6]==r and len(l)==9
        k=tuple(l[:3])
        assert k not in domains and window[k]==int(l[3])
        domains.add(k)
        for i,n in enumerate(l[4:]):cols[i]+=int(n)
    assert read('err')==[['Total',*map(str,cols)]]
    assert cols[-1]==0
    print(name,len(window),sum(window.values()),*cols)
    totals.update(dict(enumerate(cols)))
assert len(domains)==585
print('total',len(domains),*[totals[i] for i in range(5)])
