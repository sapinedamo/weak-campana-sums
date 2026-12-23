"""Regenerate 12-1 and 12-4 and scan BOTH full products by direct differences.
Run beside early.py. Assertions and the same CUDA requirements apply.
The historical prime lists enter the input check only, never the join."""
from early import pp,mask,full,pack,control,execute,log
from array import array
from hashlib import sha256
from pathlib import Path
log('source',sha256(Path(__file__).read_bytes()).hexdigest())
def lower(x):
    j=x.bit_length()-1
    a=(x<<32)>>j
    for i in range(6):
        a=a*a>>32
        bit=int(a>=1<<33)
        j=2*j+bit
        a>>=bit
    return j
def odd():
    cap=1<<97
    p5=[p**5 for p in pp if p**5<cap]
    X=[];Y=[]
    def visit(x,i,b,d,f):
        if 6*x>1<<90:
            l=12644*(lower(x)+lower(x//6 if x>=1<<90 else 1<<90))+d
            if f and l<2443700*64:X.append((x,b))
            if l+30000*64<2443700*64:Y.append((x,b))
        for j in range(i,len(p5)):
            y=x*p5[j]
            if y>=cap:break
            p=pp[j];h=b|mask[j];e=5
            while y<cap:
                c=0 if e==5 else (6800 if p==3 else 2254) if e==6 else 3599
                v=d+(c*e*lower(p) if c else 0)
                if v<2500000*64:visit(y,j+1,h,v,f or e%5)
                y*=p;e+=1
    visit(1,1,0,0,0)
    return X,Y
def mixed():
    return [[(x,b) for x,b,_ in full(5,93,[d],'f',87) if x>=(1<<90)//6] for d in (5,0)]
def work(tag,h,build,expected):
    X,Y=build()
    P=array('I',(p for p in pp[3:] if p**5<1<<h))
    d=sha256(array('Q',[len(X),len(Y),len(P)]))
    X.sort();Y.sort()
    a=pack(X);b=pack(Y)
    d.update(a);d.update(b);d.update(P)
    log('stream',tag,len(X),len(Y),len(P),d.hexdigest())
    assert d.hexdigest()==expected
    del X,Y
    execute(tag,a,b,2)
    return (len(a)//3)*(len(b)//3)
control()
n=work('12-1',97,odd,'2c3f1b7a10e8d55d9831c3a3415fa4ced822487a8bb87656b17ba635bd236755')
n+=work('12-4',93,mixed,'f9ef316db559019cf260a6d117ee054995ea6e6b94f9bf882a8cffe6a93b656f')
log('FINISHED',n)
