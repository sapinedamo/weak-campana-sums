"""Direct arithmetic checks of masks and signed endpoints, including known squares."""
import math,sys,subprocess
from pathlib import Path
if not __debug__: raise RuntimeError('Enable assertions')
def prime(p):return p>=2 and all(p%d for d in range(2,math.isqrt(p)+1))
moduli=[9,25,49]+[p for p in range(11,194) if prime(p)]
assert moduli[18]==71
squares={q:{(k*k)%q for k in range(q)} for q in moduli}
def check(exe,pure,ea,den=1):
 rows=[(38885,1457,40887492,40900115),(16381,1211135,69904233,69929012),(151,72433923,8723,72911)]
 if pure:
  # Synthetic nonprimitive checks. With P=m^6 +/- 32, u=P and v=+/-2P,
  # the tested number is P^6. The common factors exceed the last filter.
  rows+=[(3,761,1522,1522),(7,117617,235234,235234)]
 else:
  # m+2^5 and m-2^5 with m=17 and 81 both give 49.
  # m+1 and m-7^5 with m=224 and 16832 give 225 and 25.
  if ea:rows+=[(224,1,1,1),(16832,1,7,7)]
  elif den==1:rows+=[(17,1,2,2),(81,1,2,2)]
  else:
   for v in (2,-2):
    z=5001
    while True:
     m=z*z-den*v**5
     if math.gcd(z,den)==1 and all((m-r*den*v**5)%25 for r in (1,2,13)):break
     z+=2
    rows.append((m,1,2,2))
 tested=masked=checksum=checked=0
 hits=[]
 for m,u,l,h in rows:
  a=m**(6 if pure else 1)*u**5
  for b in range(l,h+1):
   for v in [b,-b]:
    if v%(8 if ea else 4)!=(1 if ea else 2):continue
    tested+=1
    j=a+den*v**5
    if v%5==0 or math.gcd(v,den)>1 or any((a-r*den*v**5)%25==0 for r in (1,2,13)):continue
    if v%9==0 or v%49==0:continue
    def keep(qs):
     return all(j%q in squares[q] and math.gcd(q,a,v)==1 for q in qs)
    if not keep(moduli[:19]):continue
    checksum=(checksum+m*v+u)%(1<<64)
    masked+=1
    if not keep(moduli[19:]):continue
    checked+=1
    if j>=0 and math.isqrt(j)**2==j:hits.append(f'SQUARE {m} {u} {v}')
 inp=''.join('%d %d %d %d\n'%r for r in rows)
 proc=subprocess.run([str(Path(exe).resolve())],input=inp,capture_output=True,text=True)
 assert proc.returncode==int(bool(hits)),proc
 actual=proc.stdout.splitlines()
 assert sorted(actual[:-1])==sorted(hits)
 assert len(hits)==2
 assert actual[-1]==f'windows {len(rows)}, signed values {tested}, mask survivors {masked}, checksum {checksum}, GMP checks {checked}, squares {len(hits)}',proc.stdout
 print('control',('pure' if pure else 'even A' if ea else 'even C'),den,actual[-1])
if __name__=='__main__':
 for name in sys.argv[1:]:
  kind=Path(name).name
  check(name,kind=='pure',kind=='evenA',int(kind[3:]) if kind.startswith('den') else 1)
