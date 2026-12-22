from pathlib import Path
import sys
sys.path.insert(0,str(Path(sys.argv[1]).resolve()/'new17/six'))
from core import F,bound
for sign,E,P in [(0,'2.614437','0'),(0,'2.967855','0'),(0,'2.291301','.886'),(1,'2.291301','0'),(1,'2.967855','.886'),(1,'4.145722','0')]:
    M=F(['20.753219','15.348424'][sign])-F(E)
    V=F('2.12610')-F(P)
    lo,hi=1,16*65536
    while lo+1<hi:
        i=(lo+hi)//2
        x,y=bound(M,V,'.17982055',i,sign)
        if x<y:lo=i
        else:hi=i
    i=hi
    a=max(bound(M,V,'.17982055',i,sign))
    c=a-F(i,65536)
    print(sign,E,P,i,int(1000*a)+1,int(1000*c)+1)
