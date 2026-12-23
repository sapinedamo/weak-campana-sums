"""Rebuild a bounded-memory host driver from new17/lower/fast.py.
The CUDA translation unit, generator and output conventions are unchanged.
Run beside fast.py in a temporary checkout to produce fast_compact.py.
"""
from pathlib import Path
from hashlib import sha256
import sys
def make(src):
    assert sha256(src).hexdigest()=='f6c5b04713e70e9770da05663eac6875dbb6297445c4de2e4acb3082c2a4bc1f'
    text=src.decode('ascii')
    start=text.index('    ids={}')
    end=text.index('    left=right=0',start)
    prepare=text[start:end].replace('for row in rows:', 'for row in rows[lo:stop]:')
    text=text[:start]+text[end:]
    enter="""    stop=0
    while a<len(rows):
        if a==stop:
            if a:ck(cu.cuMemFree_v2(sieve))
            lo=a
            stop=min(len(rows),lo+8192)
"""+''.join('        '+r for r in prepare.splitlines(keepends=True))
    enter+="""            assert 0<len(ids)<=512
        e=min(stop,int(np.searchsorted(prefix,tried+(1<<25),side='right')))
"""
    index=text.index('    while a<len(rows):')
    text=text[:index]+enter+text[text.index('        assert e>a',index):]
    assert text.count('whole[a:e]')==1
    text=text.replace('whole[a:e]','whole[a-lo:e-lo]')
    compile(text,'fast_compact.py','exec')
    return text.encode('ascii')
if __name__=='__main__':
    if not __debug__:raise SystemExit('Assertions required')
    original=Path(sys.argv[1] if len(sys.argv)>1 else 'fast.py')
    result=make(original.read_bytes())
    dest=original.with_name('fast_compact.py')
    if dest.exists():assert dest.read_bytes()==result
    else:dest.write_bytes(result)
    print('compact',sha256(result).hexdigest())
