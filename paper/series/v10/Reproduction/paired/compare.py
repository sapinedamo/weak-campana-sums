"""Check all 64 blocks of the two full integer searches against the GPU prefilter."""
from pathlib import Path
from hashlib import sha256
if not __debug__:raise RuntimeError("Enable assertions")
here=Path(__file__).parent
gpu=(here/'gpu.log').read_text().splitlines()
assert sha256((here/'lift_gpu.py').read_bytes()).hexdigest() in gpu[0]
rows=[list(map(int,x.split()[1:])) for x in gpu if x.startswith("block ")]
assert len(rows)==64
for i,name in enumerate(['cornacchia','cubes']):
    records=[list(map(int,x.split())) for x in (here/(name+'.log')).read_text().splitlines()]
    assert len(records)==32
    for j,(lo,hi,half,candidates,roots,left,both,sumx,*cases) in enumerate(records):
        assert lo==max(3,10000*j) and hi==10000*(j+1)
        count=cases[0] if i else (hi-lo+1)//2
        assert [32*i+j,count,candidates,roots]==rows[32*i+j]
        assert both==0
    print(name,'roots, left, both',*(sum(row[j] for row in records) for j in (4,5,6)))
print('PASS 64/64 blocks')
