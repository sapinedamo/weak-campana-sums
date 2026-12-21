"""Small extra interval at C=5*y**6. Outputs one list of exact boundaries."""
from core import F,lg
from math import isqrt,gcd
from pathlib import Path
assert __debug__
h=F(785,8)
g=F('2.2642')
z=(g**3-3*g)/2
assert F('.18080513')*h+F('.78436')+6*lg(F('4.5366')/(2*g)).lo>F('18.541523')
assert ((z-1/z)/2)**2>F('.992')
B=F('6.43')-F('.036509')*h-F('1.036509')*lg(F('.992')).lo
assert B<F('2.86')
Y=[]
for y in range(64063,64233,2):
    if y%5 or y%3==0 or any(y%(i*i)==0 for i in range(3,isqrt(y)+1,2)):continue
    Y.append(y)
assert (5*64061**6)**8<1<<785 and (5*64233**6)**250>1<<(98*250+37)
P=[p for p in range(7,600,2) if all(p%i for i in range(2,isqrt(p)+1))]
assert F('.31565')*lg(600).lo>F('2.86')
A=[]
def walk(q,d,r,k):
    if r>=286000*64:return
    A.append((q,d))
    for j in range(k,len(P)):
        p=P[j]
        L=(p**64).bit_length()-1
        for e,s in enumerate([31565,54654,74998],1):
            if r+s*L<286000*64:walk(q*p**e,d*p,r+s*L,j+1)
for q,d,r in [(1,1,0),(3,3,140000),(9,3,252100),(27,3,237800)]:walk(q,d,r*64,0)
assert len(set(q for q,d in A))==len(A)
print('g',g,'B',float(B),'Y',Y,'multipliers',len(A))
tot=0
rows=[]
for q,d in A:
    for y in Y:
        c=5*y**6
        a=isqrt(isqrt(992*c//(32000*q)))+1
        a+=(d-a)%(2*d)
        b=isqrt(isqrt((c-1)//(32*q)))
        if a>b:continue
        tot+=1+(b-a)//(2*d)
        rows.append(f'{y} {q} {a} {b} {d}')
print('rows',len(rows),'positions',tot)
s='\n'.join(rows)+'\n'
p=Path('cusp.txt')
if p.exists():assert p.read_text()==s
else:p.write_text(s)
