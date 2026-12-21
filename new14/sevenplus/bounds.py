from core import *
from pathlib import Path
def log(x):return ln(F(x))/ln(2)
def ceilp(x):return -((-x*10**6)//1)
def eighth(i):
    r=1<<(128*8+i)
    for j in range(3):r=isqrt(r)
    return F(r,1<<128),F(r+1,1<<128)
def main():
    # R11 114.2 and R12 n=7 intersection.
    s,K,S,M,J=row(7,'4.7 1.334 3.99 .414 .306 .374 .252')
    assert s.lo>F('1.232274')
    L,a,b=map(F,('4.7','1.334','3.99'));R=1-1/L+1/a-1/b
    lam=(1/a-1/b)/R

    assert K.hi<F("16.7469")
    X,Y=bound('16.7469','1.460','.232274',623038,1)
    assert max(X,Y)<F('110.85') and max(X,Y)-F(623038,65536)<F('101.35')
    print('initial rectangle',fmt(X),fmt(Y))
    table=[]
    for d in range(888):
        u=eighth(d+1)[1]
        t=min(F(1),1/eighth(max(d-1,0))[0])
        G=upperroot(1,4*u+2)
        H=upperroot(1 if t==1 else cbrt(t),1+t)
        V=F('1.460')+6*lg(H).hi
        M=F('16.7469')+6*lg(2*G/F('4.5366')).hi
        table.append(f'{d} {ceilp(V)} {ceilp(M)}')
    return '\n'.join(table)+'\n'
if __name__=='__main__':
    s=main()
    p=Path(__file__).with_name('cuts.txt')
    if p.exists():assert p.read_text()==s
    else:p.write_text(s)
    print('All analytic cuts reproduced.')
