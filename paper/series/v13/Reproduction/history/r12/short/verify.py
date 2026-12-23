"""Outward enclosures for the reverse comparison and the two finite interfaces."""
from pathlib import Path
import sys
if not __debug__:
    raise RuntimeError('Use Python with assertions enabled')
sys.dont_write_bytecode=True
for par in Path(__file__).resolve().parents:
    candidates=(par/'frontier9'/'degree',par/'ref'/'frontier9'/'degree',par)
    match=[p for p in candidates if (p/'scalar.py').is_file() and (p/'cert.py').is_file()]
    if match:
        sys.path.insert(0,str(match[0]))
        break
from scalar import F,I,ln,gain,cost,check_gamma
import cert
def show(tag,v):
    v=v if isinstance(v,I) else I(v)
    print(tag, v.lo*10**9//1,-((-v.hi*10**9)//1),'units 1e-9')
def lg(x):return ln(x)/ln(2)
check_gamma()
L,a,b,w,v=map(F,['2.9999','1.193','2.760','.553','.465'])
R=1-1/L+1/a-1/b
lam=(1/a-1/b)/R
assert 1<a<b/2<L/2<2
bands=((1/L,1/b,1),(1/b,1/a,2),(1/a,F(1),1))
f=lambda x:x*ln(x)
D=sum(F(i*j,4)*(f(h+t)-f(h+r)-f(l+t)+f(l+r))
      for l,h,i in bands for r,t,j in bands)
saving=8*D/R/ln(2)
show('eight real marks',saving)
assert saving.lo>F('2.683525') and saving.hi<F('2.683526')
def slope(j):return 2*(gain(L,a,b,w,I(0),F(j))+gain(L,a,b,v,ln(2)/2,F(j)))
s=slope(5)
assert s.lo>F('1.126446215') and s.hi<F('1.126446216')
for j,c in [(6,'.02254'),(7,'.03599'),(20,'.068')]:
    assert (slope(j)-s).lo>F(c)
phi=cost(L,a,b)/ln(2)
Q=(F(1,2)-1/L+1/(2*a)-1/b)/R
y22=(1/a-2/b)/(2*R)
evenT=24*lam-24*Q-10
oddT=7*s-17+18*lam-24*Q+4*y22
assert evenT<F('-4.69704') and oddT.hi<F('-6.1122')
assert phi.hi<F('-.638583277') and lam<F('.416524524') and lg(5).hi<F('2.3219281')
n=cert.n=2048
cert.X=[((1<<cert.M)*cert.e(k+1,n)+cert.e(k,n)-1)//cert.e(k,n) for k in range(n)]
P,Q0=cert.maps(-5)
J,B=cert.run(P,Q0,0,1,0,6)
print('Graeffe certificate',J, B)
assert J==6665018 and B<F('13.42926')
prices=[F(c)*e*lg(p) for c,e,p in [('.02254',6,5),('.02254',6,7),('.03599',7,3),('.068',6,3)]]
for i,x in enumerate(prices):
    show('correction '+str(i),x)
    assert x.lo>F('.30')
    if i: assert x.lo>prices[i-1].hi
for odd,t in enumerate(['-4.69704','-6.1122']):
    base=F('13.42926')+24*(1-F('.638583277'))+F(t)+10*F('.416524524')*F('2.3219281')
    for signed in [False,True]:
        K=base-signed*F('2.683525')
        show('budget odd='+str(odd)+' signed='+str(signed),K)
        if signed: assert K<F('24.437')
        limits=[F('1.275')-odd+(K-x)/F('.25289243') for x in prices]
        for i,h in enumerate(limits):show('h '+str(i),h)
        if signed:assert limits[0].hi<F('90' if odd else '97')
        elif odd:assert limits[0].hi<101 and limits[1].hi<F('100.250')
        else:assert limits[0].hi<108 and limits[1].hi<107
assert F('5.83')**20<2**51 and F('2.83')**2>8
print('All directed tests passed.')
upper=F(1067,1024)
ell=F('6')
assert (ell-1)**2<4*ell*upper and ell<F(1000,698)**5
assert lg(ell).hi<F('2.585')
J,B=cert.run(P,Q0,0,1067,10,6)
assert J==9293837 and B<F('13.466')
print('Extended Graeffe certificate',J,B)
for odd,t in enumerate(['-4.69704','-6.1122','-9.1618']):
    K=I(F('13.466'))+24*(1-F('.638583277'))+F(t)+10*F('.416524524')*F('2.3219281')-F('2.683525')
    show('extended K index '+str(odd),K)
    assert K.hi<F('24.437')
    base=F('1.2925')-int(odd>0)
    h0=base+K/F('.25289243')
    h1=base+(K-prices[0])/F('.25289243')
    show('before correction',h0)
    show('with correction',h1)
    assert h0.hi<F(['98','92','80'][odd])
    assert h1.hi<F(['97','93','80'][odd])
print('Extended inequalities passed.')
