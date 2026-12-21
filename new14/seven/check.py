"""Check domains, cuts and counts against the GPU ledger. Run in this directory."""
import contextlib, io, re, sys, json
from pathlib import Path
from hashlib import sha256
import controls
if not __debug__:raise RuntimeError('assertions required')
def main():
    p=Path(__file__).resolve().parent
    def read(q):return (p/q).read_text()
    g=read('diff.log').splitlines()
    assert 'fallback=false' in g[0] and sha256((p/'diff.py').read_bytes()).hexdigest()==g[0].split()[-2]
    rec=json.loads(g[1].split(' ',2)[2].rsplit(' ',1)[0])
    assert rec['backend']=='cuda' and rec['fallback'] is False and rec['hi']==15000 and rec['version']=='2.0.0'
    assert g[3]=='rough 550328 4817983' and g[4]=="b''"
    assert g[5].startswith('window -1 21 250 5250 ')
    controls.check('diff.log',1,0,[-1])
    assert g[7]=='G Q lim 66329 100 2358691' and g[-1].startswith('COMPLETE ') and len(g)==425
    cpu=read('domain.log').splitlines()
    assert len(cpu)==210 and cpu[0]==g[7] and cpu[-1]=='pairs 266942043851'
    tally=[[0,0,0] for _ in range(7)]
    if '--quick' not in sys.argv:
        import bounds,domain
        assert bounds.main()==read('cuts.txt')
        assert repr(read('cuts.txt')) in read('diff.py')
        assert len(domain.primes())==1754
        it=domain.domain(domain.primes())
    for k in range(208):
        h=k+680
        text=cpu[k+1]
        assert text==g[8+2*k][7:].rsplit(' ',1)[0]
        window,n,m,pairs=map(int,text.split()[:4])
        assert h==window and 0<pairs<=n*m<2**32-2000000 and m<2**16
        if '--quick' not in sys.argv:
            j,A,C=next(it)
            assert h==j and text==' '.join(map(str,domain.digest(j,A,C)))
            assert A[:,2].max()<=len(C)
        row=g[9+2*k].split()
        assert row[0]=='records' and row[4:6]==['0','[]'] and 0<=int(row[3])<=int(row[1])<2000000
        assert re.fullmatch('[0-9a-f]{64}',row[2])
        for j,x in enumerate((pairs,int(row[1]),int(row[3]))):tally[k//32][j]+=x
    if '--quick' not in sys.argv:assert next(it,None) is None
    for k,row in enumerate(tally):print(85+4*k,min(89+4*k,111),*row)
    totals=[sum(l)for l in zip(*tally)]
    assert totals[0]==266942043851 and totals==[int(n)for n in g[-1].split()[1:4]]
    print('total',*totals)
    print('Domain ledger checked. Verifying all powerfulness tests separately requires a CUDA run.')
if __name__=='__main__':main()
