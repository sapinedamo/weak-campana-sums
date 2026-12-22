"""Project each remaining branch under S onto the size and odd orders of C.
Use eighth-bit upper endpoints and downward costs in thousandths.
"""
from budget import cap,f,rev
from core import *

# If a<106, c>=96.51 implies u<621937/65536 in the signed n=7 case.
r=F(621937,65536)
assert r>106-F('96.51')
assert bound('11.177965','1.46','.1860427',621937,1)[0]-r<F('96.51')
assert 5*F('.06313')*lg(7).lo>F('.886')
assert 5*F('.06313')*lg(13).lo>F('1.168')
assert 5*F('.15656')*lg(5).lo>F('1.168')
assert 6*F('.09109')*lg(5).lo>F('1.168')
assert 5*F('.0635')*lg(5).lo>F('.576')
assert 7*F('.1077')*lg(5).lo>F('.576')
assert F('20.753219')-F('5.404795')==F('15.348424')

@lru_cache(None)
def front(d,ep):
    return f(1/(cap(max(0,d-1))-F(1,1<<48)),ep)
def grid(ep,params,first):
    rho,V,tau,M,amax,cmax,fee1,fee2=map(F,params.split())
    I,J=int(-(-8*amax//1)),int(-(-8*cmax//1))
    for role,P in enumerate((0,fee1,fee2)):
        i=I-1
        for j in reversed(range(first,J)):
            while i>=max(664,j) and rho*i/8+P>=V+front(i-j,ep):
                i-=1
            if i<max(664,j):continue
            # Ignore E when the ratio exceeds the short reverse table.
            if i-j>=120:t=10**9
            else:t=1+int((M+rev(i+1-j,ep)-tau*j/8)*1000//1)
            if t>0:yield j,role,t

def tables():
    specs=[
       (0,'.036509 2.12610 .17982055 20.753219 144.35 137.91 .886 1.168',0),
       (1,'.036509 2.12610 .17982055 15.348424 128 118.18 .886 1.168',0),
       (0,'.037203 .108193 .18080513 18.541523 115.21 111.88 .576 .576',600),
       (0,'.036509 1.46 .1860427 16.557904 121.54 114.36 .886 .886',56)]
    for b,spec in enumerate(specs):
        for row in grid(*spec):print(b,*row)
    # For C>A use the uniform lower bound on K_1.
    for j in range(688,876):
        t=1+int((F('20.753219')-F('.35303')-F('.17982055')*j/8)*1000//1)
        # By sx17:shape only the zero-charge inputs survive from c=106.
        if j>=848:t=1
        if t>0:print(4,j,0,t)
if __name__=='__main__':tables()
