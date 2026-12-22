"""Cross-check the independent domain enumeration and complete scan."""
from pathlib import Path
import sys

def check(tag):
    rows, pool, factors, totals = {
        '': (2260,218980,90557,4),
        '4': (1387,280974,119684,2),
        '6': (1591,222954,90557,2),
        '7': (4329,280974,119684,2)
    }[tag]
    a=Path('audit'+tag+'.log').read_text().splitlines()
    r=Path('scan'+tag+'.log').read_text().splitlines()
    assert a[0]=='independent C '+str(pool)
    assert r[0]=='Small factors '+str(factors)
    assert r[1]==f'C {pool} jobs {rows}'
    assert len(a)==rows+1 and len(r)==rows+2+totals
    requests=[line.split()[1:] for line in Path('ranges'+tag+'.txt').read_text().splitlines() if line.startswith('A ')]
    assert len(requests)==rows
    assert min(int(v[5]) for v in requests)=={'':136,'4':70,'6':127,'7':70}[tag]
    for rq,ad in zip(requests,a[1:],strict=True):
        assert rq[:5]==ad.split()[:5]
    tot={}
    for x,y in zip(a[1:],r[2:-totals],strict=True):
        assert y.split()[:8]==x.split(), (x,y)
        m,e,i,q,t,n,b,z,k,h,g=map(int,y.split())
        assert 0<=g<=h<=k<=z<=n*b
        s=tot.setdefault((m,e),[0,0,0,0])
        s[0]+=z;s[1]+=k;s[2]+=h;s[3]+=g
    if tag=='4':tot[4,1]=[0,0,0,0]
    assert len(tot)==totals
    for row in r[-totals:]:
        m,e,n,k,h,g=map(int,row.split()[1:])
        assert tot[m,e]==[n,k,h,g] and g==0
    if tag=='4':del tot[4,1]
    return tot
assert __debug__
combined={}
for tag in (sys.argv[1:] or ['4','6','7','']):
    combined.update(check(tag))
for (m,e),values in sorted(combined.items()):print(m,e,*values)
totals=list(map(sum,zip(*combined.values())))
if not sys.argv[1:]:
    assert len(combined)==9 and totals[0]==47615940993
print('Total',*totals)
