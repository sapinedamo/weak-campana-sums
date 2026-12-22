"""Replay only rows that reached the exact GMP predicate and check adjacent squares."""
import subprocess,sys,tempfile,os,math,shutil
from pathlib import Path
assert __debug__

jobs,fn,src="ord6.txt","ord6.out","upper.cpp"
lines=[l for l in Path(fn).read_text().splitlines() if int(l.split()[-2])!=0]
selected={tuple(l.split()[:3]) for l in lines}
windows=[l for l in Path(jobs).read_text().splitlines() if tuple(l.split()[:3]) in selected]
if not lines:sys.exit(0)
with tempfile.TemporaryDirectory() as tmp:
    ct=Path('scan.cpp').read_text()
    needle='assert(J>0);'
    assert ct.count(needle)==1
    ct=ct.replace(needle,needle+'\n#pragma omp critical\n{cerr<<"post "<<X<<" "<<Y<<" "<<u<<" "<<v<<" "<<J<<endl;}')
    (Path(tmp)/'scan.cpp').write_text(ct)
    shutil.copyfile('upper.cpp',Path(tmp)/'upper.cpp')
    subprocess.run(['g++','-std=c++17','-O3','-march=native','-fopenmp','-mprefer-vector-width=512',src,'-o','capture','-lgmpxx','-lgmp'],cwd=tmp,check=True)
    r=subprocess.run(['./capture'],cwd=tmp,input='\n'.join(windows)+'\n',text=True,capture_output=True,check=True,env=dict(os.environ,OMP_NUM_THREADS=os.environ.get('OMP_NUM_THREADS','1')))
    assert set(lines)<=set(r.stdout.splitlines())
    records=[s for s in r.stderr.splitlines() if s.startswith('post ')]
    assert len(records)==sum(int(l.split()[-2]) for l in lines)
    for s in sorted(records):
        X,Y,u,w,J=map(int,s.split()[1:])
        assert J==X*u**5+Y*w**5 and J>0
        z=math.isqrt(J)
        assert z*z<J<(z+1)**2
        print(s,'lower root',z,'excess',J-z*z,flush=True)
        assert all(277%p for p in range(2,17))
        assert J%277==170 and pow(J,138,277)==276
