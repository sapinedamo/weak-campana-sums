"""Check arithmetic consequences of two Gaussian comparison inequalities."""
from pathlib import Path
import sys
root=Path(sys.argv[1]).resolve() if len(sys.argv)>1 else Path(__file__).resolve().parents[5]
sys.path.insert(0,str(root/'new17'/'large'))
from scalar import F,ln
if not __debug__:raise RuntimeError('Assertions must be enabled')
def log(x):return ln(F(x))/ln(2)
def rev(R,B,T,e,k):
    K=F(B)+24*(1-F('.638583277'))+F(T)+k*F('.416524524')*F('2.3219281')
    return ((K+log(R))/F('.126446215')+log(4*R+2)-2*e)/2
def pair(X,B,T,D,E,e,k,target):
    X=F(X)
    ts=[(4,'13.472'),(64,'12.699'),(256,'11.968')]
    if X>256:ts.append((X,'11.835'))
    r=max(rev(x,b,T,e,k).hi for x,b in ts)
    b5=F('1.69303' if k==10 else '3.26287')
    f=((F(B)+24*(1-F('.644029093'))+F(D)-F(E)-b5*log(5))/(2*F('.088577030'))+1-e+log(4*X/(4*X-1))).hi
    print('reverse, forward in upper millionths',-((-r*10**6)//1),-((-f*10**6)//1),target)
    assert max(r,f)<F(target)
for args in [
    (4096,'11.439846','-6.1122','10.407444','0',1,10,'149.36'),
    (4096,'11.439846','-9.1618','8.189037','0',1,10,'136.84'),
    (1024,'11.466316','-6.1122','10.407444','1.013',1,10,'143.80'),
    (F(2048,3),'11.477787','-4.69704','9.253554','0',0,10,'144.06'),
    (256,'11.516336','-4.69704','8.37082','0',0,10,'139.30'),
    (256,'11.516336','-4.69704','8.28134','0',0,10,'138.80'),
    (1024,'11.466316','-6.1122','10.407444','0',1,6,'128.934'),
    (256,'11.516336','-9.1618','8.189037','0',1,6,'116.695'),
    (256,'11.516336','-4.69704','9.253554','0',0,6,'123.704')]: pair(*args)
assert rev(256,'11.968','-6.1122',1,10).hi<F('144.06')
for X in (4096,8200):
    lhs=F('.129892')*(2*F('144.06')-log(4*X+2).hi+2)+F('.312415')
    rhs=F('11.835')+F('10.284397')+log(X).hi
    print('initial reverse slack',float(lhs-rhs))
    assert lhs>rhs
s=F('1.129892')
for B,base in [('11.655073','15.98128'),('11.643945','15.99113')]:
    low=((s-1)*(2*F('144.06')+2)+F('.312415')+2-F(B)-F('10.284397')-2*log(F(32769,32768)).hi)/s
    assert low>F(base)
    print('rounded intercept above',base)
assert log(F(4*2**17,9)+2).hi<F('15.98128')
assert 2*(s-1)/s>F('.2299') and 1/F('1.129893')>F('.885')
