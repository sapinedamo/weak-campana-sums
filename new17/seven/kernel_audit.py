"""Build CPU controls from the exact device strings in the reviewed lower scans.

Requirements: Python 3, NumPy, and a C++17 compiler with unsigned __int128.
This checks integer arithmetic and scheduling, without asserting CUDA equivalence.
"""
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory
from math import isqrt
import os
import subprocess
import numpy as np

if not __debug__:
    raise RuntimeError('Assertions must be enabled')
HERE = Path(__file__).resolve().parent
EXPECTED = {'scan.py':'ae9b32fdae2ec58cade5c5ea875a7264d0373a129cc4a951383d16e3b799395f',
            'fast.py':'f6c5b04713e70e9770da05663eac6875dbb6297445c4de2e4acb3082c2a4bc1f'}
primes = [p for p in range(3,128,2) if all(p%k for k in range(2,isqrt(p)+1))]
characters = {2:primes[::-1][:24],3:[p for p in reversed(primes) if p%3==1][:14]}
upper = 1<<26
lower = 0
while lower+1 < upper:
    m = (lower+upper)//2
    if m**5 < 1<<128:
        lower = m
    else:
        upper = m
assert lower**5 < 1<<128 <= (lower+1)**5

for name,digest in EXPECTED.items():
    data = (HERE.parent/'lower'/name).read_bytes().replace(b'\r\n',b'\n')
    # Only the two reviewed deterministic source-generation fragments run.
    if sha256(data).hexdigest() != digest:
        raise RuntimeError('Review source changes before rerunning controls for '+name)
    text = data.decode()
    start = text.index('src=r"""')
    end = text.index('    idx=np.argsort',start)
    tail = text.index('src+=r"""',end)
    ns = dict(plist=primes, ps=characters, f=np.array([1,131,137],np.int64), np=np)
    exec(text[start:end],ns)
    ns['makekey'](2)
    ns['makekey'](3)
    exec(text[tail:text.index('source=src',tail)],ns)
    src = ns['src']
    print(name,digest,'generated source',sha256(src.encode()).hexdigest(),flush=True)
    with TemporaryDirectory(dir=HERE) as tmp:
        dest = Path(tmp)
        (dest/'device.inc').write_text(src)
        exe = str(dest/'controls')
        command = [os.environ.get('CXX','g++'),'-std=c++17','-O2','-I'+tmp,
                   '-DFULL_FAST='+str(int(name=='fast.py')),'-DROUGH_LIMIT='+str(lower),
                   str(HERE/'partner_checks.cpp'),'-o',exe]
        subprocess.run(command,env=dict(os.environ,TMPDIR=tmp),check=True)
        subprocess.run([exe],check=True,cwd=tmp)
