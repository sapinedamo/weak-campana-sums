"""Counts and independent CRT checks. Give any completed band names, or none for the full table."""
from pathlib import Path
import sys,hashlib
assert __debug__
names=['base','lower','middle','top']
def read(f):
    return [r.split() for r in Path(f).read_text().splitlines()]
def count(b):
    records=read(b+'.out')
    assert [z[:6] for z in records]==read(b+'.control')
    assert len({tuple(z[:3]) for z in records})==len(records)
    assert all(len(z)==9 and int(z[5])>=int(z[6])>=int(z[7])>=int(z[8])==0 for z in records)
    s=[sum(int(z[i]) for z in records) for i in range(3,9)]
    assert read(b+'.err')==[['Total']+list(map(str,s[1:]))]
    return [len(records)]+s
print('run pairs windows progressions positions after83 after251 squares')
sums=[]
for b in (sys.argv[1:] or names):
    assert b in names+['nine','order']
    s=count(b)
    print(b,*s)
    sums.append(s)
print('total',*[sum(c) for c in zip(*sums)])
if Path('direct.log').is_file():
    xx=read('direct.log')
    assert xx[-1][0]=='FINISHED'
    assert hashlib.sha256(Path('direct.py').read_bytes().replace(b'\r\n',b'\n')).hexdigest() in xx[0]
    gpu={tuple(z[1:3]):z[3:-1] for z in xx if z[0]=='pair'}
    assert len(gpu)==2
    cpu={tuple(z[1:3]):z[4:8] for z in read('nine.out')}
    assert all(cpu[p]==row for p,row in gpu.items())
