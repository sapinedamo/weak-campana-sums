"""Rebuild the exact prime stream without the optional CUDA prime provider."""
import hashlib,json,math
from pathlib import Path
if not __debug__:raise RuntimeError("enable assertions")
n=2**24
flags=bytearray([1])*(n+1)
for i in range(2,math.isqrt(n)+1):
    if flags[i]:flags[i*i::i]=bytes((n-i*i)//i+1)
buf=''.join(f"{i}\n" for i in range(2,n+1) if flags[i]).encode()
data=json.loads(Path(__file__).with_name('receipt.json').read_text())
assert hashlib.sha256(buf).hexdigest()==data['bytes_sha256']
assert len(buf.splitlines())==data['prime_count']
Path('primes.txt').write_bytes(buf)
print('Prime stream matches original receipt')
