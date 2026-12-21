"""Refine each sign using the odd radical, without a second height traversal."""
from core import *
from bisect import bisect_right
from pathlib import Path
import gzip,csv,hashlib
def sq(x):return F(isqrt((x.numerator<<128)//x.denominator)+1,1<<64)
def rt(j):
    v=1<<(16*64+j)
    for _ in range(4):v=isqrt(v)
    return F(v+1,1<<64)
def rnd(x):return ceil(x*10**6)
def makecuts(sign):
    V,R,G=[],[],[]
    for j in range(480):
        t=rt(-j)
        w=F(j,16)
        h=upperroot(t if j==0 else cbrt(t),1+sign*t)
        g=upperroot(1,4*rt(j+1)+2*sign)
        V.append(rnd(F('2.1261')+6*lg(h).hi-F('.036509')*w))
        R.append(rnd(6*lg(2*g/F('4.5366')).hi))
        G.append(rnd(F('3.199')+2*lg(1+2*sq(t)+sq(4*sq(t*t+t)+4*sq(t))).hi-F('.08582')*w))
    assert V==sorted(V,reverse=True) and R==sorted(R) and G==sorted(G,reverse=True)
    return V,R,G
def lower(n):return (n**128).bit_length()-1
def candidates():
    with gzip.open('projection.csv.gz','rt')as f:
        for item in csv.DictReader(f):
            C=int(item['C']); y=int(item['y']); w=int(item['w'])
            assert w*y**7==C
            yield C,w,lower(C),lower(w)
def main():
    assert F('.31565')*lg(7).lo>F('.8859') and F('.04114')*5*lg(3).lo>F('.326')
    cuts=[makecuts(s) for s in (0,1)]
    sharp=[]
    for sign,M in [(0,'21.12578'),(1,'21.12578'),(1,'15.82841')]:
        i,a,c=decide(F(M),F('1.24020'),F('.232274'),sign)
        sharp.append((int(100*a),int(100*c)))
        decide(F(M),F('1.60310'),F('.232274'),sign)
    assert sharp==[(11715,11025),(11728,11036),(10572,9646)]
    data=list(candidates())
    assert len(data)==105843
    assert hashlib.sha256(''.join(str(c)+'\n' for c,*_ in data).encode()).hexdigest()=='9501ef918af4c2f4fa1f6b16b00497e01cbb25458cec9a8b734b553679c90b92'
    print('input',len(data),flush=True)
    out=[]
    for C,w,c,v in data:
        status=[]; exact=(C**100).bit_length()-1
        for sign,M,hmax,cmax in [(0,21125780,12929,11985),(1,21125780,12932,11988),(1,15828410,12132,10893)]:
            V,R,G=cuts[sign]
            j=max((85*128-c-1)//8,bisect_right(R,232274*c//128-M))
            forced=(C%4==3) ^ bool(sign)
            def fits(penalty,gauss):
                return (exact<cmax and j<480 and 100*(c+8*j)<128*hmax and
                        36509*c//128+penalty<V[j] and
                        (177150*c+423590*v)//(7*128)+gauss<G[j])
            top,z=sharp[len(status)]
            if exact<z and 100*(c+8*j)<128*top and fits(885900,326000):status.append(2)
            elif not forced and fits(0,0):status.append(1)
            else:status.append(0)
        if any(status):out.append((C,w,*status))
    for k in [2,3,4]:
        a=[r for r in out if r[k]]
        print(k,len(a),sum(r[k]==1 for r in a),sum(r[k]==2 for r in a),len(set(r[1] for r in a)),min(r[0] for r in a),max(r[0] for r in a))
    print('union',len(out),len(set(r[1] for r in out)),sum(r[2]==r[3]==2 for r in out))
    table='C,w,difference,sum,sum_with_S\n'+''.join(','.join(map(str,r))+'\n'for r in out)
    print('csv',hashlib.sha256(table.encode()).hexdigest())
    if '--emit' in __import__('sys').argv:Path('refined.csv.gz').write_bytes(gzip.compress(table.encode(),mtime=0))
if __name__=='__main__':main()
