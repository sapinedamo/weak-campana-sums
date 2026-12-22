"""Reconcile normalized device records with the independently counted input arrays."""
import hashlib,sys
from pathlib import Path
if not __debug__:raise RuntimeError("keep assertions enabled")
limit=int(sys.argv[1]) if len(sys.argv)>1 else 97
assert limit in (95,97)
data={}
for name in ['recount.log','highcounts.log'][:1+(limit==97)]:
    for l in Path(name).read_text().splitlines():
        H,r,c,a,rect,live,after,squares,ha,hc=l.split()
        data[int(H),int(r)]=[int(v) for v in (c,a,rect,live,after,squares)]+[ha,hc]
assert set(data)=={(h,r) for h in range(87,limit) for r in (1,3)}
done=set()
for f in ['scan','extra','high'][:2+(limit==97)]:
    source='high.py' if f=='high' else 'window.py'
    digest=hashlib.sha256(Path(source).read_bytes().replace(b'\r\n',b'\n')).hexdigest()
    txt=Path(f+'.log').read_text()
    assert 'fallback=false '+digest in txt and 'prime control 155805' in txt
    assert 'FINISHED ' in txt
    checks=[]
    total=0
    for l in txt.splitlines():
        a=l.split()
        if a[0]=='domain':
            k=tuple(map(int,a[1:3]))
            if k[0]:
                assert k not in done
                assert list(map(int,a[3:6]))==data[k][:3] and a[6:8]==data[k][6:8]
        if a[0]=='COMPLETE':
            h,r,size,hits,good,primitive=map(int,a[1:7])
            assert k==(h,r)
            if h:
                assert size==data[k][2] and 0<good<=hits<=size and primitive==0
                assert k not in done
                data[k].extend([hits,good,primitive]);done.add(k)
                total+=good
            else:checks.append((r,size,good,primitive))
    assert checks==[(1,61250,5876,4748),(3,61250,5876,4746)]
    assert f'checked {total} nonprimitive' in txt
assert done==set(data)
def add(rows):return [sum(x) for x in zip(*rows)]
rows=[]
print("H raw_C rectangle A_lt_C new_exclusions squares_removed hits powerful primitive")
for h in range(87,limit):
    s=add([[v[0],*v[2:6],*v[8:]] for (H,r),v in data.items() if h==H])
    print(h,*s)
    if h<=91:
        m=[]
        for f in ['low','tail'][:1+(h>87)]:
            a=Path(f+str(h)+'.log').read_text().strip().splitlines()[-1].split()
            assert a[0]=='total' and a[-1]=='0'
            m.append(int(a[1]))
        assert sum(m)==s[2]
    rows.append(s)
s=add(rows)
print('all',*s)
print('remaining',126178-s[3],'squares',80681-s[4])
print('complete independent CPU pair count for H=87..91',add(rows[:5])[2])
