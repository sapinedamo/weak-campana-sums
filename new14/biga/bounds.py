from core import *
from pathlib import Path
def log(x):return ln(F(x))/ln(2)
def ceilp(x):return -((-x*10**6)//1)
def eighth(i):
    r=1<<(128*8+i)
    for j in range(3):r=isqrt(r)
    return F(r,1<<128),F(r+1,1<<128)
def main():
    X,Y=bound('13.437','.168','.1824731',364613,1)
    assert max(X,Y)<F('97.75') and max(X,Y)-F(364613,65536)<F('92.19')
    print('initial rectangle',fmt(X),fmt(Y))
    r=F(1,16384)
    assert F('.168')+6*lg(upperroot(cbrt(r),1+r)).hi < 83*F('.036509')
    print("c > 69")
    table=[]
    for d in range(8*29+1):
        u=eighth(d+1)[1]
        t=min(F(1),1/eighth(max(d-1,0))[0])
        G=upperroot(1,4*u+2)
        H=upperroot(1 if t==1 else cbrt(t),1+t)
        V=F('.168')+6*lg(H).hi
        M=F('13.437')+6*lg(2*G/F('4.5366')).hi
        table.append(f'{d} {ceilp(V)} {ceilp(M)}')
    return '\n'.join(table)+'\n'
if __name__=='__main__':
    s=main()
    p=Path(__file__).with_name('cuts.txt')
    if p.exists():assert p.read_text()==s
    else:p.write_text(s)
    print('All analytic cuts reproduced.')
