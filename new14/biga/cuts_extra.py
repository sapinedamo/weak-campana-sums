from core import *
from pathlib import Path
def cycle():
    data=[]
    for m,v in [(12,'-3.1012'),(13,'-2.7749')]:
        for i in range(8*83,8*(92 if m==12 else 93)):
            low=F('0.031970')*i/8-F(v)
            for k,p in [(1,'0'),(3,'.87'),(5,'.768'),(7,'.92'),(25,'.921')]:
                if m==12 and k>1:continue
                t=low+F(p)
                if t>=F('6.36832'): continue
                lo,hi=0,100
                while lo+1<hi:
                    h=(lo+hi)//2
                    if 6*lg(upperroot(cbrt(F(h,100)),1+F(h,100))).hi<t:lo=h
                    else:hi=h
                data.append(f'{m} {i} {k} {lo}')
    return '\n'.join(data)+'\n'
if __name__=='__main__':
    txt=cycle()
    p=Path('extra.txt')
    if p.exists():assert txt==p.read_text()
    else:p.write_text(txt)
