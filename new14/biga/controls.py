"""Independent CPU check of both small positive controls by ordinary trial division."""
from math import gcd
from pathlib import Path
import re
def trial(n):
    p=2
    while p*p<=n:
        if n%p==0:
            n//=p
            if n%p:return False
            while n%p==0:n//=p
        p+=1
    return n==1
def check(file,scale,odd,signs):
    counts=[0,0,0]
    for x in range(1,14,2):
        for q in [1,3,5]:
            a=scale*q*x**4
            for c in range(2-odd,501,2):
                if a<=c:continue
                for t in signs:
                    counts[0]+=1
                    if trial(a+t*c):
                        counts[1]+=1
                        if gcd(a,c)==1:counts[2]+=1
    print(file,*counts)
    p=Path(__file__).with_name(file)
    if p.exists():
        line=p.read_text().splitlines()[6]
        assert [int(x) for x in line.split()[3:5]]==counts[1:]
if __name__=='__main__':
    check('grid.log',1,0,[1,-1])
