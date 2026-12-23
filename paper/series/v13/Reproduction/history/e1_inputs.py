"""Recompute each marked input stream, prime list and SHA-256 digest.

This independent check audits coverage of the inputs. For a fresh check
of the outputs also run both search passes described in README.md.
"""
import hashlib
from pathlib import Path
import re
import struct
import subprocess
import sys
import tempfile

if not __debug__:
    raise RuntimeError("Use the default Python assertion settings")
ROOT = Path(__file__).resolve().parent

def expected(name):
    if name == 'control':
        ds = [expected('9-45')] + [expected(f'{i}-0') for i in (10,11,12)]
        assert len(set(ds)) == 1
        return ds[0]
    batch, key = name.split('-')
    file = f"{'g' if batch=='9' else 't'}_{key}.bin"
    path=ROOT / ('r'+batch)
    if batch=='10' and key in ('7','8'):
        path=path/'seven'
    ds = [line.split()[0] for p in path.glob('binary*.sha256')
          for line in p.read_text().splitlines() if line.split()[-1]==file]
    assert len(ds)==1, (name,ds)
    return ds[0]

def audit(name, exe):
    digest = hashlib.sha256()
    with subprocess.Popen([exe, name], stdout=subprocess.PIPE) as proc:
        stream = proc.stdout
        raw = stream.read(24)
        assert len(raw)==24
        digest.update(raw)
        a,c,n = struct.unpack('<QQQ',raw)
        remaining = 24*(a+c)
        while remaining:
            data = stream.read(min(remaining,1<<20))
            assert data
            digest.update(data)
            remaining -= len(data)
        primes = stream.read()
        assert len(primes)==4*n
        digest.update(primes)
        assert proc.wait()==0
    got = digest.hexdigest()
    assert got == expected(name),(name, got, expected(name))
    print(name,a,c,n,struct.unpack('<I',primes[-4:])[0],got,flush=True)

def main():
    source=ROOT/'e1_inputs.cpp'
    names=re.findall(r'^    [{]"([0-9-]+|control)",',source.read_text(),re.M)
    assert names and len(set(names))==len(names)
    if len(sys.argv)>1:
        assert set(sys.argv[1:])<=set(names)
        names=sys.argv[1:]
    with tempfile.TemporaryDirectory() as t:
        exe=Path(t)/'e1_inputs'
        subprocess.run(['g++','-std=c++17','-O3','-Wall','-Wextra',source,'-o',exe],check=True)
        print("test A C primes last_prime SHA256")
        for name in names:
            audit(name,exe)
    print(len(names),"input streams verified")
if __name__=="__main__":
    main()
