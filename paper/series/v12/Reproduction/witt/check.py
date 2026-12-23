"""Check the form of the external Witt declarations in a separate local checkout.
This is a provenance and statement check. It does not run a proof assistant.
"""
import re,sys,hashlib
from pathlib import Path
if not __debug__:raise RuntimeError('enable assertions')
folder=Path(sys.argv[1])
# Git blob IDs apply to the repository contents before line-ending conversion.
ids={
 'Reports/Counted.md':'81c079f30fea29091ada9dadb36f6dc492420828',
 'WittABC/Project11/Counted.lean':'9f506b5ab9783147712d6ea82795e826cd1058a7',
 'WittABC/Campana/Merged.lean':'9837f3cab9981c26153da12f5f240f2911e3696e',
 'Logs/CountedNanoda.txt':'2a7302c2711f762c3c955ce209ddbaab0101f811'}
text={}
for name,gid in ids.items():
    b=(folder/name).read_bytes().replace(b'\r\n',b'\n')
    assert hashlib.sha1(b'blob '+str(len(b)).encode()+b'\0'+b).hexdigest()==gid
    text[name]=b.decode('utf8')
    print(name,hashlib.sha256(b).hexdigest())
source=text['WittABC/Campana/Merged.lean']
report=text['Logs/CountedNanoda.txt']
assert 'Checked 138295 declarations with no errors' in report
assert set(re.findall(r'^axiom (\S+?)(?:\.\{| )',report,re.M))=={'propext','Classical.choice','Quot.sound'}
for name,constant,orders in [('heightCounted',525339,()),('campana245Merged',52017,(2,4,5)),('campana334Merged',51784,(3,3,4))]:
    decl=' '.join(report.split('theorem WittABCIndependent.'+name+' :',1)[1].split(':=',1)[0].split())
    assert 'WittABC.tower (OfNat.ofNat 3) (OfScientific.ofScientific '+str(constant)+' Bool.true 3)' in decl
    assert 'Counted' not in decl
    if orders:
        assert 'theorem '+name+' (source : Counted)' in source
        assert 'PrimitiveSum a b c' in decl
        for i,q in zip('abc',orders):assert 'Full (OfNat.ofNat '+str(q)+') '+i in decl
        assert 'Max.max (Max.max a b) c' in decl
    else:
        assert 'Triple.rad t) (OfNat.ofNat 42)' in decl and 'Triple.c t) (OfNat.ofNat 41)' in decl
        assert 'LE.le' in decl and 'LT.lt' in decl
    print('Combined declaration',name,'orders' if orders else 'radical',orders or (42,41),'tower argument in thousandths',constant)
print('Checked the reported statements. External proof execution was not repeated.')
