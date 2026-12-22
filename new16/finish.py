"""Prepare and check the public-format projection after all the GPU passes."""
from pathlib import Path
import hashlib,gzip,sys,csv,io
from collections import Counter
import check_gpu
assert __debug__
base=Path(__file__).resolve().parent
check_gpu.main()
src=gzip.decompress((base/'upper/before_pure.csv.gz').read_bytes())
assert hashlib.sha256(src).hexdigest()=='a6136500e467a68c5002305d897e24d56077780d83ad74c53b4ed2f641fb4df4'
out=[src.decode().splitlines()[0]]
by={}
for t in csv.reader(src.decode().splitlines()[1:]):
    C,w,d,s,q=map(int,t)
    assert C>=1<<93 and (not q or (C>=1<<100 and q==w==1))
    assert (s or d) and 0<=q<=s<=2 and 0<=d<=2
    out.append(','.join(map(str,(C,w,d,s,0))))
    v=by.setdefault(C.bit_length()-1,Counter())
    v['all']+=1;v['both']+=bool(d and s);v['tri']+=C%3==0
    for k,z in enumerate([d,s,0]):v[k,z]+=1
assert len(out)==63324 and sum(t['both'] for t in by.values())==24567
v=('\n'.join(out)+'\n').encode()
f=io.StringIO()
print('floor_log2_C,distinct_C,both_signs,divisible_by_3,diff_type1,diff_type2,sum_type1,sum_type2,S_type1,S_type2',file=f)
for b,q in sorted(by.items()):
    print(b,q['all'],q['both'],q['tri'],*[q[k,n] for k in range(3) for n in [1,2]],sep=',',file=f)
for name,blob in [('Campana_247_R16.csv',v),('strata_R16.csv',f.getvalue().encode())]:
    file=base.parent/'data'/name
    if '--emit' in sys.argv:file.write_bytes(blob)
    assert file.read_bytes()==blob
    print(name,hashlib.sha256(blob).hexdigest())
