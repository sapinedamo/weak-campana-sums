"""Reconcile every difference packet, then project the R16 unsigned union.

The transcript check is independent of elapsed times and device addresses.
It cannot replace a device replay or establish the comparison assumptions.
"""
from pathlib import Path
from hashlib import sha256
from collections import Counter
import csv,io,sys
if not __debug__: raise RuntimeError('Assertions required')
here=Path(__file__).resolve().parent
repo=here.parents[1]
def digest(path):return sha256(path.read_bytes()).hexdigest()
def fields(name):
    return [s.split() for s in name.read_text().splitlines()]
def family(i):return 'higher_A' if i>=293 else 'higher_C' if i>=193 else 'pure'
def verify():
    packets=fields(here/'packets.log')
    domain={int(r[0]):r for r in packets}
    ids=[*range(293,311),*range(193,215),*range(93,101),118,*range(101,118)]
    assert len(packets)==len(domain)==66 and list(domain)==ids
    audit=fields(here.parent/'seven/partner_audit.log')
    assert sorted(r[:5] for r in audit if r and len(r)==8 and r[5:7]==['distinct','inputs'])==sorted(packets)
    seen=set()
    controls={('special',18):(50,150,51,50,45),('special',450):(50,150,54,50,45),('pure',450):(297,21681,297,297,297)}
    rows=[]
    for name,src,want in [('special','scan',ids[:40]),('pure','fast',ids[40:])]:
        log=fields(here/(name+'.log'))
        assert log[0][0]=='cuda' and 'fallback=false' in log[0] and log[0][-2]==digest(here/(src+'.py'))
        assert log[2]==['rough','5789596','50859007']
        assert log[4][:6]==['prime','control','13848','cuda','2.0.0','False']
        assert log[5][:2]==['generator',digest(here/'domain.py')]
        assert log[-1][0]=='FINISHED' and len(log[-1])==2
        pos=6
        for tag in ([0,0] if name=='special' else [0])+want:
            r=log[pos];pos+=1
            assert r[0]=='domain' and len(r)==7 and int(r[1])==tag
            step,count,n=map(int,r[2:5])
            if name=='pure':
                split=log[pos];pos+=1
                assert split[:2]==['sieve',str(tag)]
                u,v=map(int,split[2:4])
                assert u>0 and v>0 and u+v<=n
            else:u=v=0
            t=log[pos];pos+=1
            assert t[:4]==['COMPLETE',str(tag),str(step),str(n)]
            assert len(t)==9 and len(bytes.fromhex(t[7]))==32
            hits,good,prim=map(int,t[4:7])
            assert 0<=prim<=good<=hits<=n
            if tag==0:
                assert (count,n,hits,good,prim)==controls.pop((name,step))
                continue
            assert tag not in seen and r[1:6]==domain[tag] and prim==0
            seen.add(tag)
            rows.append((family(tag),tag-200 if tag>=293 else tag-100 if tag>=193 else tag,step,count,n,u,v,hits,good,prim,r[5],t[7]))
        assert pos+1==len(log)
    assert not controls and sorted(seen)==sorted(ids)
    for group in ['higher_A','higher_C','pure','total']:
        a=[r for r in rows if group in ('total',r[0])]
        print(group,len(a),*[sum(q[k] for q in a) for k in range(3,10)])
    assert sum(q[4] for q in rows)==3297710960676
    return rows
def write(name,columns,rows):
    f=io.StringIO();wr=csv.writer(f,lineterminator='\n')
    wr.writerow(columns.split());wr.writerows(rows)
    path=repo/'data'/name;data=f.getvalue().encode()
    if '--emit' in sys.argv:path.write_bytes(data)
    assert path.read_bytes()==data
    print(name,digest(path))
if __name__=='__main__':
    rows=verify()
    write('search_247_R17.csv','family floor_log2_C stride progressions positions queue_plain queue_strip returned powerful primitive domain_sha256 returned_sha256',rows)
    old=repo/'data/Campana_247_R16.csv'
    assert digest(old)=='9b29e7f6a86b4417e7eaed1a3b16609f35d30aa1c25d92a7be0c32150cb14d5a'
    new=[];bins={}
    for line in list(csv.reader(old.read_text().splitlines()))[1:]:
        C,w,d,s,q=map(int,line)
        assert not q and 93<=C.bit_length()-1<=118
        if s:
            new.append([C,w,0,s,0])
            stats=bins.setdefault(C.bit_length()-1,Counter())
            stats[s]+=1;stats[0]+=C%3==0
    assert len(new)==44094 and len(set(r[1] for r in new))==92
    print('before S',len(new),'with S',0)
    write('Campana_247_R17.csv','C w difference sum sum_with_S',new)
    write('strata_R17.csv','floor_log2_C distinct_C both_signs divisible_by_3 diff_type1 diff_type2 sum_type1 sum_type2 S_type1 S_type2',
          [[b,t[1]+t[2],0,t[0],0,0,t[1],t[2],0,0] for b,t in sorted(bins.items())])

