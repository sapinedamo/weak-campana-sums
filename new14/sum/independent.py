"""CPU reconstruction via descending prime recursion and counts of residue classes."""
from math import isqrt,gcd
from pathlib import Path
from functools import lru_cache
from bound import table
import ast,hashlib,json
rates=table()
assert ast.literal_eval(Path("scan.py").read_text().split("RATES=")[1].splitlines()[0])==rates
assert [[int(u) for u in row.split()]for row in Path('rates.txt').read_text().splitlines()]==list(map(list,rates))
assert 32**2*750000**10>2**205 and 140000**48>2**820
def primes(n):
    ps=[]; composite={}
    for k in range(2,n+1):
        if k not in composite:
            ps.append(k)
            if k*k<=n:composite[k*k]=k
        else:
            p=composite.pop(k)
            x=k+p
            while x in composite:x+=p
            if x<=n:composite[x]=p
    return ps
pp=primes(750000)
assert pp[:3]==[2,3,5]
print('primes',len(pp))
@lru_cache(None)
def pol(p):
    # Indexed by v_p(A) modulo four. Rates in units of 10^-5.
    return tuple((15656 if e%p==0 else (6313,9109,10714)[e-5])*e for e in [5,6,7])
@lru_cache(None)
def lg(p):return 64*(p.bit_length()-1)+((p**64)>>(64*(p.bit_length()-1))).bit_length()-1
@lru_cache(None)
def R(q,d):
    return tuple(j for j in range(1,19,2)if (1+32*q*(d*j)**4)%9 in (0,1,2,4,5,7,8))
def count(q,d,z):
    # z is the inclusive upper bound for q*x^4
    m=isqrt(isqrt(z//q))//d
    return sum((m+18-r)//18 for r in R(q%9,d%9))
def yvalues():
    s={i:[] for i in range(785,820)}
    for y in range(79001,140000,2):
        if y%3==0:continue
        if any(y%(k*k)==0 for k in range(5,isqrt(y)+1,2)):continue
        c=y**6
        j=(c**8).bit_length()-1
        if j in s:s[j].append(c)
    return s
def numbers(Y,t,B):
    high=(Y[-1]-1)//32
    low=Y[0]*t//3200000
    def value(q,d,left,upto):
        if q*d**4>high or left<=0:return (0,0)
        mult=1
        z=count(q,d,high)-count(q,d,low)
        for j in range(2,upto):
            p=pp[j];l=lg(p)
            if q*d**4*p**5>high or 31565*l>=left:break
            for e,r in enumerate(pol(p),1):
                f,h=value(q*p**e,d*p,left-l*r,j)
                mult+=f;z+=h
        return mult,z
    return tuple(map(sum,zip(*(value(3**j,1 if j==0 else 3,64*(B-b),len(pp))
                          for j,b in enumerate([0,140000,252100,237800])))))
def test():
    Y=yvalues()
    d=Path('domain.log').read_text().splitlines()
    assert len(d)==36
    total=0
    for (i,g,t,B),rec in zip(rates,d[:-1],strict=True):
        qs,num=numbers(Y[i],t,B)
        v=qs,num,len(Y[i]),num*len(Y[i])
        print(i,*v,flush=True)
        assert list(map(int,rec.split()[1:6]))==[i,*v]
        total+=v[-1]
    assert total==int(d[-1].split()[1])==69035641644
    print('Total',total)
if __name__=='__main__':test()
