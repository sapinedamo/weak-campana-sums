"""Replay exactly the same CUDA pair search with the independent prime table.
Example: py -3.14 -u public_replay.py window.py 91 92 93 > fresh.log
This does not provide or require the private PrimeLabCUDA library.
"""
import sys,hashlib
from pathlib import Path
script=sys.argv.pop(1)
assert script in ('window.py','high.py')
source=Path(script).read_text()
l=source.index('sys.path.insert(')
r=source.index('def split(seq):',l)
src=source[:l]+'''N=2100000
pp=primes(N)
assert len(pp)==155805
log('prime control',len(pp),'independent sieve')
'''+source[r:]
src=src.replace("hashlib.sha256(Path(__file__).read_bytes()).hexdigest()","replay_hash")
print("public replay with independent prime generation")
exec(compile(src,'public_replay','exec'),dict(__name__="__main__",__file__=script,replay_hash=hashlib.sha256(src.encode()).hexdigest()))
