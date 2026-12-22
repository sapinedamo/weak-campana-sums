"""Replay the R17 signed search or inspect its records and surviving factors."""
import csv,gzip,hashlib,os,sys,tempfile,subprocess
from fractions import Fraction as F
from pathlib import Path
from tail_jobs import values
if not __debug__:raise RuntimeError("Enable assertions")
home=Path(__file__).resolve().parent
out=home/'remaining.csv.gz'
os.chdir(home)
os.environ.setdefault("OMP_NUM_THREADS","2")
def sha(path):
 digest=hashlib.sha256()
 with open(path,'rb') as f:
  for chunk in iter(lambda:f.read(1048576),b''):digest.update(chunk)
 return digest.hexdigest()
def records():
 with open('signed.csv',newline='') as f:
  for r in csv.DictReader(f):
   yield {k:v if k in ('even','sha256') else int(v) for k,v in r.items()}
def binary(r):
 if r['even']=='A':return 'evenA'
 if r['Y']!=1:return 'den'+str(r['Y'])
 return 'pure' if r['low']>=84 else 'general'
def expected(r):
 return ('windows {windows}, signed values {signed}, mask survivors {survivors}, '
         'checksum {checksum}, GMP checks {gmp}, squares {squares}').format(**r)
def runner(recs):
 with tempfile.TemporaryDirectory() as root:
  td=Path(root)
  if '--full' in sys.argv or '--controls' in sys.argv:
   kinds=sorted({binary(r) for r in recs})
   subprocess.run(['sh','buildtail.sh',td,*kinds],check=True)
   subprocess.run([sys.executable,'control.py',*(td/k for k in kinds)],check=True)
  if '--full' not in sys.argv and '--windows' not in sys.argv:return
  for rec in recs:
   target=td/'jobs.txt'
   with target.open('wb') as f:
    subprocess.run([sys.executable,'tail_jobs.py',str(rec['low']),str(rec['high']),rec['even'],str(rec['Y'])],check=True,stdout=f)
   assert sha(target)==rec['sha256']
   step,o=(8,1) if rec['even']=='A' else (4,2)
   windows=signed=0
   with target.open('rb') as f:
    for line in f:
     m,n,l,h=map(int,line.split())
     signed+=(h-o)//step-(l-1-o)//step+(-l-o)//step-(-h-1-o)//step
     windows+=1
   assert (windows,signed)==(rec['windows'],rec['signed'])
   if '--full' in sys.argv:
    with target.open('rb') as f:got=subprocess.check_output([td/binary(rec)],stdin=f,text=True).strip()
    assert got==expected(rec),(got,expected(rec))
   print('matched',rec['even'],rec['low'],rec['high'],rec['Y'],flush=True)
def summary(recs):
 with gzip.open('factors.csv.gz','rt') as f:original=[line.strip() for line in f]
 removed=set()
 for r in recs:
  assert r['squares']==0
  row=list(values(r['low'],r['high'],r['even'],r['Y']))
  assert len(row)==r['factors']
  current={(r['even'],X,r['Y']) for X,_,_ in row}
  assert len(current)==len(row) and not removed.intersection(current)
  removed.update(current)
 remaining=[original[0]]
 for even in 'CA':
  rr=[r for r in recs if r['even']==even]
  low=min(r['low'] for r in rr)
  print(even,'bands',len(rr),'cutoff',low)
  print('factors windows signed values survivors gmp squares',*[sum(r[k] for r in rr) for k in ('factors','windows','signed','survivors','gmp','squares')])
  left=[]
  for line in original[1:]:
   s,X,Y,a,b=line.split(',')
   if s!=even:continue
   X,Y,a,b=map(int,(X,Y,a,b))
   assert ((s,X,Y) in removed)==(X*Y>=2**low)
   if X*Y>=2**low:continue
   left.append((X,Y,a,b));remaining.append(line)
  coeff={(a,b) for X,Y,a,b in left}
  print('remaining pairs, X, Y, coefficients',len(left),len({r[0] for r in left}),len({r[1] for r in left}),len(coeff))
  print('a_A=1, a_C=1, both>1, largest product',sum(a==1 for a,b in coeff),sum(b==1 for a,b in coeff),sum(a>1 and b>1 for a,b in coeff),max(a*b for a,b in coeff))
  print('maximum XY',max(X*Y for X,Y,a,b in left))
  sigma,q,V,n6=(92030,110962,995842,253261) if even=='C' else (95853,113575,118961,235569)
  assert 0<n6<6*q
  h=F('144.06')
  l=(h-low+(sigma*h+F(n6*low,6)-V-2135000)/q)/5
  print('lower bound for 100 log2(uv)',int(100*l))
 print('all factors windows signed values survivors gmp squares',*[sum(r[k] for r in recs) for k in ('factors','windows','signed','survivors','gmp','squares')])
 raw=('\n'.join(remaining)+'\n').encode()
 if '--lists' in sys.argv:out.write_bytes(gzip.compress(raw,mtime=0))
 assert gzip.decompress(out.read_bytes())==raw
 assert hashlib.sha256(raw).hexdigest()=="60fb870c791f0687f4d4211b237c236cca22fb44d088b025a9c0c5758f4bdd63"
 print(out.name,'decompressed SHA256',hashlib.sha256(raw).hexdigest())
if __name__=='__main__':
 manifest=Path("signed.csv").read_text(encoding="ascii").encode("ascii")
 assert hashlib.sha256(manifest).hexdigest()=="917fb17e74b6e115cf20329dbf248167206c4ea97dca359ed0ce7eaebe2c2e89"
 recs=list(records())
 summary(recs)
 runner(recs)
