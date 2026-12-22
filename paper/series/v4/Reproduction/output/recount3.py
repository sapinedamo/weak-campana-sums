"""Count the signed progression jobs for 3 | J independently using Moebius inversion."""
from recount import math,np,setup,groupby,read,sys,defaultdict
assert __debug__
def expected(s,X,Y,jobs):
    ea=s=='A'
    scale=2 if ea else 1
    m=(10 if ea else 40)*27
    a=8 if ea else 4
    b=27*a
    step=b*(5 if Y%5 else 1)
    rem=[]
    for t in range(1,m,2):
        if math.gcd(t,15)!=1:continue
        u=scale*t
        if not ea and u%8!=X%8:continue
        r2=Y%8 if ea else 2
        A=X*u**5
        r3=pow((9-A)*pow(Y,-1,27),11,27)
        w=r2+a*((r3-r2)*pow(a,-1,27)%27)
        for z in (range(1,5) if Y%5 else [0]):
            r=w+b*((z-w)*pow(b,-1,5)%5) if Y%5 else w
            assert 0<=r<step and r%a==r2 and (A+Y*r**5)%27==9
            if (A+Y*r**5)%5 not in (1,4):continue
            if X*Y%5 and A*pow(Y*r**5,-1,25)%25 in (1,2,13): continue
            rem.append((t,r))
    assert len(rem)<=144
    inv=np.array([pow(t,-1,m) if math.gcd(t,m)==1 else 0 for t in range(m)])
    windows=[]
    for i,l,h,u0,u1 in jobs:
        assert 0<l<h<2**30 and 0<u0<=u1<2**28
        assert (X*(l-1)**5)**8<1<<(1152+i)<=(X*l**5)**8
        assert (X*(h-1)**5)**8<1<<(1153+i)<=(X*h**5)**8
        windows.append(((l-1)//scale,(h-1)//scale,u0,u1))
    rows=tests=0
    f=math.isqrt(max(w[1] for w in windows))
    n=X*Y
    while n%5==0:n//=5
    for v,weight in setup(f,n,1):
        z=inv[v%m]
        for t,r in rem:
            res=z*t%m
            for lo,hi,left,right in windows:
                k=np.searchsorted(v,hi,'right')
                if k==0:continue
                a,c=v[:k],res[:k]
                q=int(weight[:k]@(((hi//a-c)//m)-((lo//a-c)//m)))
                w=(right-r)//step-(left-1-r)//step+(right+r)//step-(left-1+r)//step
                rows+=q
                tests+=q*w
    return len(jobs),rows,tests
def counts():
    for k,lines in groupby(read('windows3.txt'), key=lambda r:r[:3]):
        jobs=[r[3:] for r in lines]
        print(*k,*expected(*k,jobs),flush=True)
def check():
    with open('independent3.txt') as f:a=[l.split() for l in f]
    with open('results3.txt') as f:b=[l.split() for l in f]
    assert len(a)==len(b)==1790 and len(a)==len(set(tuple(r[:3]) for r in a))
    acc=defaultdict(list)
    for i,j in zip(a,b):
        assert i==j[:6] and j[-1]=='0',(i,j)
        acc[i[0]].append(list(map(int,j[3:])))
    for k in sorted(acc):
        print(k,len(acc[k]),*map(sum,zip(*acc[k])))
    print('total',len(b),*map(sum,zip(*(list(map(int,j[3:])) for j in b))))
if __name__=='__main__':
    if len(sys.argv)>1:counts()
    else:check()
