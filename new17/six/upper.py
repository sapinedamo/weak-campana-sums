"""Joint upper bounds when A or C is outside its high-interval form."""
from core import F,lg,bound
assert F('.04864')*7*lg(5).lo>F('.79057')
assert F('.04864')*7*lg(11).lo>F('1.177867')
assert F('.04864')*7*lg(19).lo>F('1.44633')
assert F('.046')*7*lg(5).lo>F('.74766')
assert F('.08110')*8*lg(5).lo>F('1.44633')
assert F('.19052')*7*lg(7).lo>F('1.44633')
profiles=[
 ('.036509','2.12610','.17982055','20.753219',0),
 ('.036509','2.12610','.17982055','15.348424',1),
 ('.037203','.108193','.18080513','18.541523',0),
 ('.036509','1.46','.1860427','16.557904',0)]
def row(k,P,E,i,a,c):
    rho,V,t,M,ep=profiles[k]
    X,Y=bound(F(M)-F(E),F(V)-F(P),t,i,ep,rho)
    A=max(X,Y)
    C=A-F(i,65536)
    assert A<F(a) and C<F(c),(k,i,A,C)
    print(k,P,E,i,a,c,int(A*10**6)+1,int(C*10**6)+1)
# First row by the cost of an exponent above four.
# Second row by the order-four cost at three.
# Third row by the cost of leaving the indicated C shape.
row(0,'.886','0',302987,'134.69','130.07')
row(0,'.523','0',348882,'138.43','133.10')
row(0,'0','.79057',444513,'142.16','135.38')
row(1,'.886','0',453403,'117.31','110.39')
row(1,'.523','1.177867',549631,'119.34','110.95')
row(1,'0','1.44633',653999,'127.48','117.50')
row(2,'.576','0',158618,'110.94','108.52')
row(2,'.237','0',192957,'113.38','110.43')
# The sharper .78436 is the separately certified profile II deduction of R16.
row(2,'0','.78436',235556,'112.18','108.59')
row(3,'.886','0',343182,'110.97','105.73')
row(3,'.523','0',392514,'114.98','108.99')
row(3,'0','.74766',493766,'119.54','112')
