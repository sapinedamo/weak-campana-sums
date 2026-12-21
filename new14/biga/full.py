from domain import *
def primes():return [p for p in range(2,47001)if all(p%q for q in range(2,isqrt(p)+1))]
from bisect import bisect_left
def domain(primes):
    C=[];Y=[]
    def visit(x,i):
        if x>=1<<93:return
        if x>(1<<80):C.append(x)
        for j in range(i,len(primes)):
            p=primes[j];t=x*p**6
            if t>=1<<93:break
            while t<1<<93:
                visit(t,j+1);t*=p
    visit(1,1)
    C.sort()
    assert 50000**6>1<<93
    Y=[y**6 for y in range(1,50000,2) if y%3 and y**6<1<<93]
    sq=np.ones(1<<21,dtype=np.bool_)
    for p in primes:
        if p*p>=len(sq):break
        sq[::p*p]=False
    print('sizes C Y',len(C),len(Y),flush=True)
    for idx,line in enumerate(Path(__file__).with_name('extra.txt').read_text().splitlines()):
        m,i,k,t=map(int,line.split())
        assert 100*(1<<80)<t*H[i]
        q=k<<m
        l=isqrt(isqrt((H[i]-1)//q))+1
        u=isqrt(isqrt((H[i+1]-1)//q))
        d=k if k!=25 else 5
        l+=(d-l)%(2*d)
        assert u<len(sq) and q*u*u<1<<64
        x=np.arange(l,u+1,2*d,dtype=np.uint32)
        x=x[sq[x]]
        pure=i>=(699 if m==12 else 710)
        c=Y if pure else C
        z=c[bisect_right(c,t*H[i]//100):bisect_left(c,H[i+1])]
        if not len(x) or not len(z):continue
        a=np.column_stack((x,np.full(len(x),q,dtype=np.uint32),np.full(len(x),len(z),dtype=np.uint32)))
        assert 2*len(a)*len(z)<2**32-2000000 and len(z)<65536
        yield idx,a,z
if __name__=='__main__':
    n=0
    for h,A,C in domain(primes()):
        s=digest(h,A,C);print(*s);n+=s[3]
    print('pairs',n)
