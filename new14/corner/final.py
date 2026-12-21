from pathlib import Path
import sys,gzip,csv,hashlib
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'seven'))
from core import bound,F,ceil
assert __debug__
caps=[]
for sig,h,M,r in [(0,'129.125','21.200145','.2330221'),(1,'129.125','21.200145','.2330221'),(1,'121','15.700631','.2313470')]:
    left,right=0,15*65536
    while right-left>1:
        k=(left+right)//2
        if bound(M,'0',r,k,sig)[0]<F(h):left=k
        else:right=k
    b,i=min((max(F(h),bound(M,'0',r,k,sig)[0])-F(k,65536),k)for k in (left,right))
    caps.append(ceil(100*b))
    print(h,sig,i,float(b),caps[-1])
src=Path(__file__).resolve().parents[1]/'sevenplus'/'coherent.csv.gz'
raw=gzip.decompress(src.read_bytes())
assert hashlib.sha256(raw).hexdigest()=='6b39c3aeb3f2490397268d3bbad52334ebcf03c318c6e7ee4ecdcd0d17ca0e41'
out=[]
for line in csv.reader(raw.decode().splitlines()[1:]):
    c,w,*flags=map(int,line)
    bits=(c**100).bit_length()-1
    v=[f if bits<b else 0 for f,b in zip(flags,caps)]
    assert v[2]<=v[1]
    if any(v):out.append((c,w,*v))
for k in [2,3,4]:
    a=[r for r in out if r[k]]
    print(k,len(a),sum(r[k]==1 for r in a),sum(r[k]==2 for r in a),len(set(r[1] for r in a)),min(r[0] for r in a),max(r[0] for r in a))
print('union',len(out),len(set(r[1]for r in out)),sum(bool(r[2]and r[3]) for r in out))
table='C,w,difference,sum,sum_with_S\n'+''.join(','.join(map(str,r))+'\n'for r in out)
print('csv',hashlib.sha256(table.encode()).hexdigest())
if '--emit' in sys.argv:Path('final.csv.gz').write_bytes(gzip.compress(table.encode(),mtime=0))
