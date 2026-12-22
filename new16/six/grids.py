"""Regenerate the four exact input grids and compare their complete contents."""
from budget import gen
from io import StringIO
from contextlib import redirect_stdout
from pathlib import Path
from hashlib import sha256
assert __debug__
for tag in ('4','6','7',''):
    with redirect_stdout(StringIO()) as out:
        gen(tag)
    name='ranges'+tag+'.txt'
    buf=out.getvalue().encode('ascii')
    assert buf==Path(name).read_bytes()
    print(name,sha256(buf).hexdigest(),flush=True)
