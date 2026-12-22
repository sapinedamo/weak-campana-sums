"""Scan the nontrivial odd denominators for even C with the R17 filter."""
import csv, gzip, os, subprocess, sys, tempfile, shlex
sys.dont_write_bytecode=True
from refine import HERE, OLDER, profiles
from tail import run

def denominators():
    with gzip.open(HERE/'refined.csv.gz','rt') as f:
        src=csv.reader(f);next(src)
        return sorted({int(y) for s,x,y,m,n in src if s=='C' and int(y)>1 and int(x)*int(y)>=2**63})
def build(dir):
    # Substitute a single per-process constant for the compile-time denominator.
    # This avoids nine separate compilations of the same C++ filter.
    src=(OLDER/'tail.cpp').read_text()
    field='constexpr int denominator=DENOM;'
    assert src.count(field)==1
    path=dir+'/scan.cpp'
    with open(path,'w') as f:
        f.write(src.replace(field,'inline int fixed_y(){static const int y=std::atoi(std::getenv("R18_Y"));return y;}\n#define denominator fixed_y()'))
    exe=dir+'/scan'
    cmd=[os.environ.get('CXX','g++'),'-std=c++17']
    flags=shlex.split(os.environ.get('CXXFLAGS','-O3 -march=native -fopenmp'))
    if 'x86_64' in subprocess.check_output([cmd[0],'-dumpmachine'],text=True):
        flags+=['-mprefer-vector-width=512']
    subprocess.run(cmd+flags+[path,'-lgmpxx','-lgmp','-o',exe],check=True)
    return exe
if __name__=='__main__':
    ds=denominators()
    assert ds==[729,2187,3125,6561,15625,19683,59049,78125,117649]
    with tempfile.TemporaryDirectory() as d:
        exe=build(d)
        p=profiles()
        for y in reversed(ds):
            print('Y',y,flush=True)
            os.environ['R18_Y']=str(y)
            run('C',63,64,exe,y,p)
