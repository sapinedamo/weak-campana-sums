"""Use the exact CUDA program with the public reference sieve as the sole prime source."""
from pathlib import Path
import sys,hashlib
assert __debug__ and len(sys.argv)>1
script=Path('exhaust.py')
source=script.read_text()
l=source.index('sys.path.insert(')
r=source.index('def release(',l)
src=source[:l]+'''N=2500000
pp=primes(N)
assert len(pp)==183072
log('prime control',len(pp),'independent sieve')
'''+source[r:]
src=src.replace('hashlib.sha256(Path(__file__).read_bytes()).hexdigest()', 'replay_hash')
exec(compile(src,'public CUDA replay','exec'),dict(__name__='__main__',__file__=str(script),replay_hash=hashlib.sha256(src.encode()).hexdigest()))
