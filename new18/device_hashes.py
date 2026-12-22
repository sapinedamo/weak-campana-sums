"""Verify original Windows transcript bytes after LF normalization for Git."""
from pathlib import Path
from hashlib import sha256
assert __debug__
for f,h in [('gpu/sweep.log','db2e0191994fa0cb9c86b896e8bae0ee280d57afcf640ddf82f57e60e6cb2c42'),
            ('direct/even.log','b476d9e008c778aa6a5821fdc6d6a9d8d222e2d51f9c6a1eed4e8e8680d74978')]:
    b=(Path(__file__).resolve().parent/f).read_bytes().replace(b'\r\n',b'\n')
    assert sha256(b.replace(b'\n',b'\r\n')).hexdigest()==h
    print('Matched original CUDA log',f)
