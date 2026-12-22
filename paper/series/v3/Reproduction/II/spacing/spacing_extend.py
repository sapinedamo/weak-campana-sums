"""Derive a binary-safe, exact variant of the two Paper II searches."""
import sys,subprocess
from pathlib import Path
from fractions import Fraction as Q
HERE=Path(__file__).resolve().parent
def make(src):
    a=src.read_text().replace('1u<<17','1u<<19').replace('if(p>4096)','if(p>8192)').replace('((102+e-1)/e)','((109+e-1)/e)').replace('array<u128,69>', 'array<u128,130>').replace('102,17,64','109,50,94').replace('85,14,68','91,40,114')
    i=a.index('        for(int a=1;');j=a.index('        assert(minimum',i)
    for d,h,D,c,r in [(50,109,94,'1.2392','.16711'),(40,91,114,'1.1486','.19448')]:
        assert (Q(r)-6*Q(c)/d)*h>Q('2.002')
        assert D**d>=2**(3*h)
    code=''
    for d,D in [(50,94),(40,114)]:
        code+=f'        if(d=={d}){{\n'
        for x in range(1,D+1):
            l,r=0,1<<117
            while l+1<r:
                m=(l+r)//2
                if m**3 < x**d:l=m
                else:r=m
            assert (r-1)**3<x**d<=r**3
            code+=f'            minimum[{x}]=(u128({r>>64}ull)<<64)+{r%(1<<64)}ull;\n'
        code+='        }\n'
    a=a[:i]+code+a[j:]
    return a.replace('>4096 each','>8192 each').replace('v*=p;  // <2^(102+17)','if(v>cap/p)break; v*=p;').replace('Independent exact replay','Extended exact test').replace('spacing.cpp -o spacing','spacing_new.cpp -o spacing_new')
if __name__=='__main__':
    repo=Path(sys.argv[1] if len(sys.argv)>1 else 'repo')
    s=make(repo/'paper/series/v2/Reproduction/II/spacing.cpp')
    (HERE/'spacing_new.cpp').write_text(s)
