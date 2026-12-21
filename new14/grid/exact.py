"""Finite tests of exact endpoint matching. Python >= 3.10, assertions enabled."""
from collections import Counter
from itertools import product
import json

def trial(Z,w,count):
    if w==0:
        return list(range(Z))
    assert 0<2*w<=Z
    streams={}
    for r in range(w):
        t=Z-w+(r-Z)%w
        assert Z-w<=t<Z and t%w==r
        p=list(range(r,t+1,w))+[Z,Z+r]
        n=[w,t,t+w,w+Z]
        b=[w,t,Z,t+w,w+Z]
        for typ,v in zip(('old','new','back'),(p,n,b)):
            assert v[-1]-v[0]==Z and sorted(v)==v
            spans=list(zip(v,v[1:]))
            streams[typ,r]=[(y,x) if typ=='back' else (x,y) for x,y in spans][::-1]
    kept=[]
    def take(a,r):
        return streams[a,r].pop()
    def emit(a,r,i):
        assert take(a,r)==(i,i+w)
        kept.append(i)
    def cancel(a,r,s):
        x,y=take(a,r)
        l,h=take('back',s)
        assert (x,y)==(h,l)
        assert min(x,l)==min(y,h) and max(x,l)==max(y,h)
        count['matches']+=1
    for i in range(Z-w):
        emit('old',i%w,i)
    for r in range(w):
        cancel('new',r,r)
    for r in range(w):
        cancel('old',r,r)
    for r in range(w):
        cancel('old',(r-Z)%w,r)
    for i in range(Z-w,Z):
        emit('new',i%w,i)
    for r in range(w):
        cancel('new',r,r)
    assert all(not stream for stream in streams.values())
    assert kept==list(range(Z))
    count['emitted']+=Z
    count['chains']+=1
    return kept

def main():
    if not __debug__: raise ValueError('Do not disable assertions')
    count=Counter()
    cache={}
    for Z in range(2,129):
        for w in range(Z//2+1):
            cache[Z,w]=trial(Z,w,count)
    for Z in (3,7,15):
        for widths in product(range(Z//2+1),repeat=3):
            previous=list(product(*(cache[Z,w] for w in widths[:-1])))
            rows=[p+(i,) for p in previous for i in cache[Z,widths[-1]]]
            assert rows==list(product(range(Z),repeat=3))
            for i in range(Z):
                assert [a[:-1] for a in rows[i::Z]]==previous
            count['triple_grids']+=1
            count['triple_rows']+=len(rows)
    print(json.dumps(dict(count), indent=2, sort_keys=True))

if __name__=='__main__':
    main()
