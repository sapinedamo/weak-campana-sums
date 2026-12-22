"""A second forward dihedral test preserving the R15 order corrections."""
from profiles import *
sys.path.append(str(here.parents[1]/'new14/seven'))
from forward import forward
A=F('1.156')
s,M=forward('1.156 .36993 .28109 .13684')
D=int(s*S)
V0=int(M*S)
def g(i,w,k):
    return gain(F(5),A,F(2),F(w),[S0,S1][i],F(k,2))
s4=3*(g(0,'.36993',4)+g(1,'.28109',4))
def excess(e,x,y):
    return int((3*(g(0,x,e)+g(1,y,e))-s4).lo*S)
e5=excess(5,'.404','.307')
e6=excess(6,'.426','.318')
efree=excess(10**6,'.51','.319')
def three(e,w):
    R=1-F(1,5)+1/A-F(1,2)
    a=5*F(1,3)
    B0=(6*(1/A-F(1,2))-4*((1-1/A)/2+1/A-1/a))/R
    v=3+B0-e*s4
    for i,m in enumerate(w):
        h=F(e-3+2*i,2)
        d=h-(F(1,2) if 2*h%3==0 else 1)
        z=F(m)
        assert z*a<1
        q=clip_integral(1,A,h,-3*z*h)
        if 3*d>=h:q+=clip_integral(A,a,-3*d,3*z*h)
        else:
            assert h==1 and d==0
            q+=1/A-1/a
        v+=6*(h*g(i,z,2*h/(h-d))+q/(3*R))
    return int((v*lg(3)).lo*S)
e3=three(5,('.2763','.2652'))
print('new direct constants D V excess5 excess6 free p3-order5',D,V0,e5,e6,efree,e3)
assert 0<D<36509 and e3>0 and e5>=60000 and e6>85000 and efree>140000
