"""Additional restrictions by height on the lists left by the signed search."""
from verify import *
import csv
with gzip.open(home/'remaining.csv.gz','rt') as f:
    data=list(csv.reader(f))[1:]
for i,parity in enumerate('CA'):
    a=[tuple(map(int,r[1:])) for r in data if r[0]==parity]
    assert set(a)<=out[i]
    log3=(3**scale).bit_length()-1
    bonus=[t[-1][0]*log3 for t in tables]
    for low in (h0,F('148.263'),F('149.2')):
        def possible(rec,three=False):
            X,Y,x,y=rec
            k,cost=charges[X,Y]
            if three and Y%3==0:return False
            return all(v+(bonus[j] if three and X%3 else 0)<ceiling(j,i,k,low) for j,v in enumerate(cost))
        r=[t for t in a if possible(t)]
        r3=[t for t in r if possible(t,True)]
        coeff={(x,y) for X,Y,x,y in r}
        coeff3={(x,y) for X,Y,x,y in r3}
        print('refined', parity,str(float(low)),len(r),len(coeff),len(r3),len(coeff3),max(x*y for x,y in coeff),max(x*y for x,y in coeff3))
        # A fifth power of 5 in X or Y can vanish in either coefficient.
        # First require that neither full input contain 5, then project.
        unit={(x,y) for X,Y,x,y in r if (X*Y)%5}
        plus=[residues(x,y,1) for x,y in sorted(unit)]
        assert plus==[residues(x,y,-1) for x,y in sorted(unit)]
        print('unit',parity,str(float(low)),len(unit),*[sum(t) for t in zip(*plus)])
