from core import *
from budget import params,rows
def check(m,a,b,w,v,x,y,rho,vmax,tf,jlow):
 L,a,b,w,v=map(F,['5',a,b,w,v])
 R=1-1/L+1/a-1/b
 lam=(1/a-1/b)/R
 Q3=((1-1/a)/2+1/a-3/L)/(3*R)
 b3=6*lam-12*Q3
 G0=lambda h,k:gain(L,a,b,F(k),S0,F(h))
 G1=lambda h,k:gain(L,a,b,F(k),S1,F(h))
 s=3*(G0(2,w)+G1(2,v))
 B4=4*s-3+3*lam-6*Q3-9*G1('1.5','.231')
 B5=5*s-3-6*G0(1,'.313')-12*G1(2,v)
 B6=6*s-3-9*G0('1.5','.313')-15*G1('2.5','.309')
 B7=9*G0(2,w)+3*G1(2,v)-3
 T=12*cost(L,a,b)/ln(2)+(3+b3)*lg(3)
 H=F(m,2)
 kind=True if b==2 else 'wide'
 J=6*(local(H*F(x),S0,L,a,b,R,m,kind)+local(H*F(y),S1,L,a,b,R,m,kind))
 V=T+s*m-J
 rho,vmax=F(rho),F(vmax)
 assert s.lo>1+rho and V.hi<vmax
 assert T.hi<F(tf) and J.lo>F(jlow)
 assert vmax+F('6.36832')-83*rho<F({4:'2.424',6:'1.939',7:'2.424',8:'1.888',9:'1.888'}[m])
 print('m beta s T J V available',m,float(b),*map(fmt,(s,T,J,V,V+F('6.36832')-83*(s-1))))
 if b==2:
    assert m in (4,7) and 1<a<L/4
    delta=(ln(L/(3*a))/20+ln(F(3,2))/20-S0/10)/R
    B4-=6*delta
    ternary=['.26','.60','1.54','2.09']
 else:
    assert b==2*a+F('.00001')
    ternary=['.18','.86','1.93','2.45']
    for e,u,j,c,d in [(5,'.40','.30','.0759','.0744'),(6,'.42','.31','.1124','.1097'),(7,'.44','.32','.1334','.1305'),(8,'.45','.32','.1462','.1430'),(1000000,'.51','.32','.2052','.2001')]:
        ex=3*(G0(F(e,2),u)+G1(F(e,2),j))-s
        assert ex.lo>F(d if m in (4,7) else c)
        print(e,fmt(ex))
 for c,B in zip(ternary,[B4,B5,B6,B7]):
    assert ((b3-B)*lg(3)).lo>F(c)
 print('three',*[fmt((b3-B)*lg(3)) for B in [B4,B5,B6,B7]])

wide={4:('.035313','-1.04940'),6:('.034689','-1.55098'),7:('.035921','-.96301'),**params}
narrow=('.037770','-.89588')
for m,a,w,v,x,y,T,J in [
 (4,'1.0925','.36699','.27885','.44143','0','1.406569','6.59722'),
 (6,'1.1016','.36547','.2777','.47183','.11327','1.376166','9.13528'),
 (7,'1.0829','.36861','.28008','.36483','.14563','1.441588','9.65604'),
 (8,'1.1101','.36407','.27664','.48162','.16991','1.349964','11.66474'),
 (9,'1.0969','.36625','.27829','.39872','.18878','1.391549','12.28156')]:
 check(m,a,str(F(a)*2+F('.00001')),w,v,x,y,*wide[m],T,J)
check(4,'1.1028','2','.37432','.28442','.42035','0','.037845','-.83018','1.452494','6.43406')
check(7,'1.1049','2','.37414','.28429','.3703','.13855',*narrow,'1.447111','9.60738')
for p,c,e in [(37,'.0759',5),(11,'.1124',6),(5,'.1334',7),(5,'.2052',5)]:
    assert F(c)*lg(p).lo*e>F('1.939')
assert 6*F('.1124')*lg(7).lo>F('1.888')
assert F('.86')+5*F('.0759')*lg(7).lo>F('1.888')
assert F('.86')+5*F('.0759')*lg(11).lo>F('1.939')
assert F('.86')+6*F('.1124')*lg(5).lo>F('1.939')
assert 5*F('.0744')*lg(97).lo>F('2.424')
assert 8*F('.1430')*lg(5).lo>F('2.424')
assert len(list(rows(7)))==37
assert 6*lg(upperroot(1,2)).hi<F('6.36832')
for m in [6,7,8,9]:
 s,V=narrow if m==7 else wide[m]
 for ep in [0,1]:
    k,A,C=[
     (123472,'95.68','93.79'),(136239,'97.09','95.01'),
     (158162,'98.03','95.62'),(168304,'99.16','96.60'),
     (83003,'93.06','91.79'),(98915,'94.83','93.32'),
     (118201,'95.33','93.52'),(131300,'96.78','94.78')][(m-6)*2+ep]
    x,y=bound('16.250632',V,'.18119504',k,ep,s)
    print('cut',m,ep,k,float(max(x,y)),float(max(x,y)-F(k,65536)))
    assert max(x,y)<F(A) and max(x,y)-F(k,65536)<F(C)
for ep,k,A,C in [(0,163931,'98.44','95.93'),(1,173722,'99.53','96.88')]:
    x,y=bound('16.250632','-.83018','.18119504',k,ep,'.037845')
    print('cut',4,ep,k,float(max(x,y)),float(max(x,y)-F(k,65536)))
    assert max(x,y)<F(A) and max(x,y)-F(k,65536)<F(C)
L,a,b,w,v=map(F,'4.9999 1.311 3.9329 .4036 .27745'.split())
def rate(w,v,j):return 3*(gain(L,a,b,w,S0,F(j,2))+gain(L,a,b,v,S1,F(j,2)))
for j,r in [(7,'.04808'),(8,'.07979')]:
    t=rate(F('.4078'),F('.2973'),j)-rate(w,v,6)
    assert t.lo>F(r)
    print('Row I extra',j,fmt(t))
assert 60000**48>1<<761 and 71000**48>1<<773
for i,j,n in [(777,761,98),(794,773,100)]:
    from budget import rt
    assert rt(i)+rt(j)<2**n
