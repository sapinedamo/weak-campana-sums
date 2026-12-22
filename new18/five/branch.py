"""Conditional pair counts for the high-height range when five divides J."""
import csv, gzip, sys
sys.dont_write_bytecode=True
from refine import HERE, profiles, feasible, stat, F, factors
if not __debug__:raise RuntimeError('Enable assertions')
def main():
    p=profiles()
    with gzip.open(HERE/'remaining.csv.gz','rt') as f:
        r=csv.reader(f);next(r)
        pairs=[(s,*map(int,k)) for s,*k in r]
    for side in 'CA':
        rows=[r for r in pairs if r[0]==side]
        h0,h1=F('144.06'),F('148.242')
        h=[r for r in rows if r[1]*r[2]%5 and r[1]*pow(r[2],-1,25)%25 in (1,7,18,24)]
        assert len({(m,n) for s,x,y,m,n in h})== (276 if side=='C' else 49)
        all5=[r for r in h if feasible(r,p,h0,h1,False)]
        both=[r for r in h if feasible(r,p,h0,h1,True)]
        print(side,'counts (factor pairs, coefficient pairs)')
        print('5|J, before height adjustment',stat(h)[:2])
        print('5|J, adjusted',stat(all5)[:2])
        print('5|J and 3|A',stat(both)[:2])
        exceptional=[(x,y) for _,x,y,_,_ in both if y>1]
        assert sorted(exceptional)==[(1,7**e) for e in range(6,10 if side=='C' else 7)]
        print('5|J, 3|A and Y>1',exceptional)
        high=[r for r in both if r[1]%3==0]
        assert all(y==1 for _,_,y,_,_ in high)
        print('5|J and 3^6|A',len(high))
        if side=='A':
            print('5|J and 3^6|A, prime factorizations of X',[factors(r[1]) for r in high])
            ex=[(x,y) for s,x,y,m,n in rows if y>1 and feasible((s,x,y,m,n),p,h0,F('149.212'),True)]
            assert sorted(ex)==sorted([(1,5**k) for k in (6,7,8)]+[(1,7**6),(7**6,5**5)])
            print('3|A and Y>1, without restriction at five',ex)
if __name__=='__main__': main()
