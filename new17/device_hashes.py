"""Check the delivered transcripts against SHA-256 observed on the Windows host."""
from hashlib import sha256
from pathlib import Path
root=Path(__file__).resolve().parent
for path,digest in [
    ('lower/special.log','b4c682d631de3f2b4d7d44a5778f28b225b179facc645e71fa070150ea46b18c'),
    ('lower/pure.log','82bb75e9ac634a1502e875d7abfe1effcad9e1259147e3ebcf04d7def2e0888b'),
    ('top/top.log','47a2689791e965b547035566fe28b6ed0ba77f859455fd41405bc44042e0978a')]:
    raw=(root/path).read_bytes()
    assert b'\r' not in raw and raw.endswith(b'\n')
    assert sha256(raw.replace(b'\n',b'\r\n')).hexdigest()==digest,path
    print('Matched original CRLF transcript',path)
