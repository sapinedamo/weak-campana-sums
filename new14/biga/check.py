"""Regenerate interval cuts and domains on the CPU and compare to CUDA logs.
See README.md to rerun the CUDA predicates themselves.
"""
from hashlib import sha256
from pathlib import Path
import io,json,contextlib,re,sys
import bounds,domain
root=Path(__file__).resolve().parent
def read(p):return (root/p).read_text()
if not __debug__:raise RuntimeError("run without -O")

def validate(program,gen,analytic,cut,source,rows,signs,expected,group):
    print(program)
    assert analytic.main()==read(cut)
    g=read(program+'.log').splitlines()
    assert sha256((root/(program+'.py')).read_bytes()).hexdigest()==g[0].split()[-2]
    assert 'fallback=false' in g[0]
    meta=json.loads(g[1].split(' ',2)[2].rsplit(' ',1)[0])
    assert meta['backend']=='cuda' and meta['fallback']==False and meta['hi']==18000
    assert g[3].startswith('rough ') and g[4]=="b''"
    assert g[5].startswith('window -1 21 250 5250 ') and int(g[6].split()[4])>0
    assert g[-1].split()[0]=='COMPLETE' and len(g)==2*rows+9
    cpu=read(source+'.log').splitlines()
    assert len(cpu)==rows+2 and cpu[0]==g[7] and int(cpu[-1].split()[-1])==int(g[-1].split()[1])
    tally=[[0]*3 for i in range(len(group)-1)]
    prime=gen.primes()
    assert len(prime)==2064 and prime[-1]<18000
    lines=io.StringIO()
    pos=0
    with contextlib.redirect_stdout(lines):
        for h,A,C in gen.domain(prime):
            assert h==664+pos
            j=8+2*pos
            rec=' '.join(map(str,gen.digest(h,A,C)))
            assert cpu[pos+1]==rec==g[j][7:].rsplit(' ',1)[0]
            assert g[j].startswith('window ')
            assert len(C)<65536 and signs*len(A)*len(C)<2**32-2000000
            assert int(A[:,2].max())<=len(C)
            parts=g[j+1].split()
            assert parts[0]=='records' and parts[4:6]==['0','[]'] and 0<=int(parts[3])<=int(parts[1])<2000000
            assert re.fullmatch('[0-9a-f]{64}',parts[2])
            r=next(k for k in range(len(tally)) if group[k]*8<=h<group[k+1]*8)
            count=int(A[:,2].sum())
            assert max(C)<gen.H[h]
            for k,a in enumerate([count,int(parts[1]),int(parts[3])]):tally[r][k]+=a
            pos+=1
    assert pos==rows and lines.getvalue().strip()==g[7]
    for i in [0,3,6,7]:print(g[i])
    print('a range, positions, returned, powerful')
    for k,t in enumerate(tally):print(group[k:k+2],*t)
    tot=[sum(ts) for ts in zip(*tally)]
    print('total',*tot)
    assert [int(x) for x in g[-1].split()[1:4]]==tot and tot[0]==expected
    print(rows,'domains regenerated. Ledger matches. No GPU computation in this check.')
validate('grid',domain,bounds,'cuts.txt','domain',120,2,10267780727,[83,86,89,92,95,98])
import extra, cuts_extra, controls
def validate_extra():
    g=read('other.log').splitlines()
    assert sha256((root/'other.py').read_bytes()).hexdigest()==g[0].split()[-2]
    assert 'fallback=false' in g[0]
    meta=json.loads(g[1].split(' ',2)[2].rsplit(' ',1)[0])
    assert meta['backend']=='cuda' and meta['fallback']==False and meta['hi']==18000
    assert g[3].startswith('rough ') and g[4]=="b''"
    assert g[5].startswith('window -1 21 250 5250 ') and int(g[6].split()[4])>0
    controls.check('other.log',1,0,[1,-1])
    controls.check('grid.log',1,0,[1,-1])
    assert cuts_extra.cycle()==read('extra.txt')
    cpu=read('extra.log').splitlines()
    assert len(g)==457 and len(cpu)==226 and cpu[0]==g[7]
    tally={12:[0,0,0],13:[0,0,0]}
    n=0
    for idx,A,C in extra.domain(domain.primes()):
        j=8+2*idx
        rec=' '.join(map(str,domain.digest(idx,A,C)))
        assert cpu[idx+1]==rec==g[j][7:].rsplit(' ',1)[0]
        assert g[j].startswith('window ')
        assert len(C)<65536 and 2*len(A)*len(C)<2**32-2000000
        assert int(A[:,2].max())<=len(C)
        parts=g[j+1].split()
        assert parts[0]=='records' and parts[4:6]==['0','[]'] and 0<=int(parts[3])<=int(parts[1])<2000000
        assert re.fullmatch('[0-9a-f]{64}',parts[2])
        m=int(read('extra.txt').splitlines()[idx].split()[0])
        count=int(A[:,2].sum())
        for i,v in enumerate([count,int(parts[1]),int(parts[3])]):tally[m][i]+=v
        assert idx==n
        n+=1
    assert n==224
    print('total m',tally)
    tot=[sum(ts) for ts in zip(*tally.values())]
    print('total',*tot)
    assert g[-1].startswith('COMPLETE ') and [int(x) for x in g[-1].split()[1:4]]==tot==[2993957223,2449,0]
    print(n,'domains regenerated. Ledger matches. No GPU computation in this check.')
validate_extra()
