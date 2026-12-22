"""Check integer grids, coefficient enclosures, stored domain audits and ledgers.
Use replay.sh to rerun the integer searches.
"""
from contextlib import redirect_stdout
from io import StringIO
from pathlib import Path
from hashlib import sha256
import subprocess,sys
from math import gcd
import budget,nseven,lower,cases,five_shape,shape_extra,pure
assert __debug__

def grid(name,generate,*args):
    with redirect_stdout(StringIO()) as stream:generate(*args)
    buf=stream.getvalue().encode('ascii')
    assert buf==Path(name).read_bytes(),name
    jobs=[row.split()[1:] for row in stream.getvalue().splitlines() if row.startswith('A ')]
    n=len(stream.getvalue().splitlines()) if name=='cases.txt' else len(jobs)
    print(name,sha256(buf).hexdigest(),n,'rows',flush=True)
    return jobs

def controls(file,values):
    assert Path(file).read_text().splitlines()==[v for n in values for v in (
        f'Small factors {n}','Trial division 50000 odd inputs, powerful 236',
        'Constructed 20000 powerful and 20000 exact first orders at 131')]

def reconcile(rows,idx,audit_file,scans,pool,ordinary=True):
    audit=Path(audit_file).read_text().splitlines()
    assert len(audit)==len(rows)+1 and audit[0]==f'independent C {pool}'
    pos=1
    totals=[0]*4
    for name,nf,lo,hi in scans:
        eligible=[r for r in rows if lo<=int(r[idx[2 if ordinary else 0]])<hi]
        scan=Path(name).read_text().splitlines()
        assert len(scan)==len(eligible)+3 and scan[0]==f'Small factors {nf}'
        assert scan[1]==f'C {pool} jobs {len(rows)}'
        tally=[0]*4
        for job,line in zip(eligible,scan[2:-1],strict=True):
            a=audit[pos].split()
            b=line.split()
            assert [job[j] for j in idx]==a[:len(idx)] and a==b[:-3],(a,b,line)
            x,y,z,k,h,g=map(int,b[-6:])
            assert g==0 and g<=h<=k<=z<=x*y
            tally=[v+w for v,w in zip(tally,(z,k,h,g))]
            pos+=1
        head=['Total',*eligible[0][:2]]if ordinary else ['Total']
        assert scan[-1].split()==head+list(map(str,tally)),name
        totals=[u+v for u,v in zip(totals,tally)]
        print(name,len(eligible),*tally)
    assert pos==len(audit)
    return totals

def main():
    controls('control.log',[59521,479241])
    controls('control_lower.log',[33916,93623,214121,492508])
    for script in ('direct','lcost','upper'):
        assert subprocess.check_output([sys.executable,'-B',script+'.py'])==Path(script+'.log').read_bytes()
        print(script,'reproduced')
    jobs=grid('ranges.txt',budget.gen)
    assert len(jobs)==519 and min(int(r[5]) for r in jobs)==6
    a=reconcile(jobs,range(5),'audit.log',[('scan.log',59521,664,751)],129826)
    jobs=grid('ranges7.txt',nseven.gen)
    assert len(jobs)==25 and min(int(r[5]) for r in jobs)==477
    b=reconcile(jobs,range(5),'audit7.log',[('scan7.log',479241,848,873)],85451)
    assert a==[3750179236,1374882465,2,0] and b==[28278744823,8249682854,0,0]
    ex=Path('examples.log').read_text().splitlines()
    for line,(i,r,y,t) in zip(ex,[(670,91,9353,3**2*15923**2),(675,107,8867,3**2*41**3*83**2)],strict=True):
        assert list(map(int,line.split()))==[i,1,r*y,y**6>>64,y**6%(1<<64)]
        A,C=32*(r*y)**4,y**6
        assert (A**8).bit_length()-1==i and A+C==t*y**4 and gcd(A,C)==y**4
    jobs=grid('lower.txt',lower.gen)
    assert len(jobs)==1196
    scans=[('low664.log',33916,664,720),('low720.log',93623,720,721),('low721.log',93623,721,752)]
    for i in range(752,848,16):scans.append((f'low{i}.log',214121 if i<800 else 492508,i,i+16))
    c=reconcile(jobs,range(5),'audit_lower.log',scans,133869)
    assert c==[250279210803,72319163708,0,0]
    print('Sum total',*[x+y+z for x,y,z in zip(a,b,c)])
    controls('control_shape.log',[492508])
    d=[0]*4
    for tag,pool,number in [('5',785,13357),('13',285,6),('',2373,378)]:
        name='shape'+tag
        jobs=grid(name+'.txt',shape_extra.gen,int(tag)) if tag else grid(name+'.txt',five_shape.gen)
        assert len(jobs)==number
        u=reconcile(jobs,[0,1,3],'audit_'+name+'.log',[(name+'.log',492508,1696,1742)],pool,False)
        d=[x+y for x,y in zip(u,d)]
    assert d[0]==24537752546
    print('Difference total',*d)
    ratio=[0]*4
    for tag,number in [('pure',169),('quarter',719)]:
        name='shape'+tag
        jobs=grid(name+'.txt',pure.gen,tag)
        assert len(jobs)==number
        u=reconcile(jobs,[0,1,3],'audit_'+name+'.log',[(name+'.log',492508,1696,1742)],24774,False)
        ratio=[x+y for x,y in zip(u,ratio)]
    print('Upper ratio total',*ratio)
    grid('cases.txt',cases.tables)
    assert Path('counts.log').read_bytes()==Path('audit_cases.log').read_bytes()
    expected=[(0,46369579,7181267,2519219),(1,4368930,852773,338633),
              (2,2034494,311357,190320),(3,1174413,281011,81191),(4,1433987,173029,0)]
    for line,record in zip(Path('counts.log').read_text().splitlines(),expected,strict=True):
        branch,allc,kept,extra=map(int,line.split())
        assert 0<=extra<=kept<=allc and (branch,allc,kept,extra)==record
        print('C projection',branch,allc,kept,extra)

    combined=Path('post_counts.log').read_bytes()
    assert combined==Path('post_audit_cases.log').read_bytes()
    table=[
        (0,7181267,6929994,6889490,2420874,4420012,3122914,0),
        (1,852773,751556,744892,307389,183597,0,0),
        (2,311357,301293,298686,180522,182894,66808,0),
        (3,281011,253946,253390,73296,0,0,0),
        (4,166284,165738,165738,0,112005,0,24774)]
    for record,line,start in zip(table,combined.splitlines(),expected,strict=True):
        assert tuple(map(int,line.split()))==record
        k,top,six,kept,extra,sq,both,tall=record
        assert start[2]>=top>=six>=kept>=extra and kept>=sq>=both
        assert both+extra<=kept and sq>=tall
        if k==4:assert start[2]-top==6745 and top-six==546
        else:assert start[2]==top and both+extra>=sq
        print('Combined',*record)
    for line,record in zip(Path('exports.log').read_text().splitlines(),table,strict=True):
        *parts,digest=line.split()
        assert len(digest)==64 and int(digest,16)>0
        assert list(map(int,parts))==[record[0],*record[3:]]
        print('Export',record[0],digest)
    assert 311744**12>2**219
    y=bytearray([1])*311744
    for p in range(2,559):
        g=p if p in (2,3) else p*p
        y[::g]=bytes(1+(len(y)-1)//g)
    small=[k for k in range(208000,289560) if y[k] and k**6>=2**106]
    large=[k for k in range(289560,311744) if y[k] and k**12<2**219]
    assert len(small)==24774 and len(large)==6745
    print('Independent y count',len(small),len(large))

if __name__=='__main__':main()
