"""Independent CRT counts and direct control cases for the paired R17 searches.

The full eligibility check uses quadratic-residue bit sets on odd squarefree v.
It does not iterate over the scanned residues r or lift any modular roots.
A separate control compiles the two original scan functions with a small harness.
"""
from collections import defaultdict
from hashlib import sha256
from math import gcd, isqrt
from pathlib import Path
from tempfile import TemporaryDirectory
import os
import subprocess
import sys
import numpy as np

if not __debug__:
    raise RuntimeError('Use Python with assertions enabled')
HERE = Path(__file__).resolve().parent
LIMIT = 320000
MAXIMUM = LIMIT**3 - 1


def cube(n):
    r = int(n**(1/3))
    while (r+1)**3 <= n:
        r += 1
    while r**3 > n:
        r -= 1
    assert r**3 <= n < (r+1)**3
    return r


def powers_and_support():
    # N = z^3 a^4 b^5, a and b squarefree and coprime.  Then y = z a b.
    squarefree = bytearray([1])*LIMIT
    for d in range(3,isqrt(LIMIT)+1,2):
        squarefree[d*d::d*d] = bytes(len(squarefree[d*d::d*d]))
    larger = [0]*LIMIT
    for p in range(3,LIMIT,2):
        if not larger[p]:
            for n in range(p,LIMIT,2*p):
                larger[n] = p
    groups = defaultdict(list)
    for y in range(3,LIMIT,2):
        groups[larger[y]].append(y)
    extra = defaultdict(list)
    for b in range(1,LIMIT,2):
        if b**5 > MAXIMUM:
            break
        if not squarefree[b]:
            continue
        for a in range(1,isqrt(isqrt(MAXIMUM//(b**5)))+1,2):
            if a*b==1 or not squarefree[a] or gcd(a,b)>1:
                continue
            v = a**4*b**5
            for z in range(1,cube(MAXIMUM//v)+1,2):
                extra[z*a*b].append(v*z**3)
    assert all(len(v)==len(set(v)) for v in extra.values())
    return squarefree,larger,groups,extra


WIDTH = (cube(MAXIMUM//2)+1)//2
FULL = (1<<WIDTH)-1
EVEN_INDEX = int.from_bytes(bytes([85])*((WIDTH+7)//8),'little') & FULL
ODD_INDEX = FULL ^ EVEN_INDEX
# Index i represents 2i+1. A square root k gives
# i = (k^2-1)/2 modulo the prime, using k^2+p if k is even.
K = np.arange(1,LIMIT//2+1,dtype=np.int64)
BASE = (K*K-1)//2
FIX = (K+1)&1


def periodic(seed, period):
    while period<WIDTH:
        seed |= seed<<period
        period *= 2
    return seed & FULL


def chars(p):
    length = p//2
    loc = (BASE[:length]+FIX[:length]*((p+1)//2)) % p
    flag = np.zeros(p,dtype=np.uint8)
    flag[loc] = 1
    seed = int.from_bytes(np.packbits(flag,bitorder='little').tobytes(),'little')
    assert seed.bit_count()==length and not (seed>>(p//2))&1
    squares = periodic(seed,p)
    units = FULL ^ periodic(1<<(p//2),p)
    return units,squares,units^squares


def split(y,larger):
    # If p divides v, the root can exist only on a first power of p in y.
    ps = []
    free = []
    while y>1:
        p = larger[y]
        ps.append(p)
        y //= p
        if y%p:
            free.append(p)
        while y%p==0:
            y //= p
    masks = [(1,0)]
    for p in free:
        masks.extend([(m*p,k+1) for m,k in masks])
    return ps,[(m,1<<(len(ps)-k-1)) for m,k in masks if k<len(ps)]


def conditions(ps,divisors,squarefree,chi):
    for m,weight in divisors:
        for parity in (1,2):
            live = squarefree
            for p in ps:
                if m%p==0:
                    live &= chi[p][0]
                else:
                    sign = pow((-parity*m)%p,p//2,p)
                    live &= chi[p][1 if sign==1 else 2]
            yield m,weight,parity,live


def eligible(N,parts):
    # d = parity*v. For N=1 mod 8 both possibilities occur.
    residue = N%8
    lim = {1:cube((N-1)//(4 if residue==5 else 16)) if residue%4==1 else 0,
           2:cube((N-1)//(8 if residue==1 else 2)) if residue!=5 else 0}
    candidates = roots = 0
    for m,weight,parity,live in parts:
        n = (lim[parity]//m+1)//2
        if not n:
            continue
        keep = live & ((1<<n)-1)
        if residue%4==3:
            keep &= EVEN_INDEX if m*((residue-1)//2)%4==1 else ODD_INDEX
        amount = weight*keep.bit_count()
        candidates += amount
        if m==1:
            roots += amount
    return candidates,roots


def calculate(squarefree,larger,groups,extra):
    flags = np.frombuffer(squarefree,dtype=np.uint8)[1:2*WIDTH:2]
    units = int.from_bytes(np.packbits(flags,bitorder='little').tobytes(),'little')
    chi = {}
    rows = [[[0,0,0,0] for _ in range(LIMIT//10000)] for __ in range(2)]
    for prime in sorted(groups):
        chi[prime] = chars(prime)
        for y in groups[prime]:
            ps,masks = split(y,larger)
            parts = list(conditions(ps,masks,units,chi))
            for kind,numbers in enumerate(((y**3,),extra.get(y,()))):
                row = rows[kind][y//10000]
                for N in numbers:
                    candidates,roots = eligible(N,parts)
                    row[0] += y//2
                    row[1] += candidates
                    row[2] += roots
                    row[3] += 1
        if prime*prime>LIMIT:
            del chi[prime]
    return rows


def compare(rows):
    for k,path in enumerate(('count.log','cubes.log')):
        data = (HERE/path).read_text().splitlines()
        assert len(data)==len(rows[k])
        print(path,'blocks',len(data))
        for i,record in enumerate(data):
            v = [int(n) for n in record.split()]
            assert (v[0],v[1])==(max(3,i*10000),(i+1)*10000)
            assert v[2:5]==rows[k][i][:3],(i,v,rows[k][i])
            if k:
                assert v[8]==rows[k][i][3]
        print('block lo hi residue_count candidates invertible_roots N_count')
        for i,row in enumerate(rows[k]):
            print(k,max(3,10000*i),10000*(i+1),*row)
        print('all inputs',k,*map(sum,zip(*rows[k])))
    print('All 64 eligibility blocks match.')


REFERENCE = r"""
constexpr U small_limit=1001ull*1001*1001;
constexpr U mod=8*3*5*7*11*13;
bool residues[mod];
unordered_set<U> small_set;
bool square(U n,U& r){
    r=sqrtl((long double)n);
    while((r+1)*(r+1)<=n)++r;
    while(r*r>n)--r;
    return n==r*r;
}
bool verify_right(U n){
    while(!(n&1))n>>=1;
    for(U d=1;d*d*d<=n;d+=2){
        U z=0, c=d*d*d;
        if(!(n%c) && square(n/c,z))return true;
    }
    return false;
}
void prepare(){
    for(int p=3;p<=4096;p+=2){
        bool prime=true;
        for(int q:orig0::primes)if(p%q==0)prime=false;
        if(prime){
            orig0::primes.push_back(p);
            orig1::primes.push_back(p);
        }
    }
    for(int i=1;i<=320000;i+=2){
        bool ok=true;
        for(int p:orig0::primes){
            if(p*p>i)break;
            if(!(i%(p*p)))ok=false;
        }
        orig0::sqfree[i]=orig1::sqfree[i]=ok;
    }
    for(U z=1;z<mod;z+=2)residues[z*z%mod]=true;
    for(U c:{1ull,2ull})for(U d=1;c*d*d*d<2*small_limit;d+=2){
        U q=c*d*d*d;
        for(U h=1;q*h*h<2*small_limit;h++)small_set.insert(q*h*h);
    }
}
struct Total{U n=0, tested=0, left=0, both=0, sumx=0;};
void control(U y,U t,Total& out){
    U N=t*y*y*y;
    bool large=N>small_limit;
    vector<U> truth,both;
    U tried=0;
    if(!large){
        // Directly enumerate odd x and look up both factors independently.
        for(U x=1;x*x<N;x+=2){
            ++tried;
            if(!small_set.count(N-x*x) || gcd(x,N)!=1)continue;
            truth.push_back(x);
            if(small_set.count(N+x*x))both.push_back(x);
        }
    }else{
        // Exhaust M=c*d^3*h^2, without any modular roots or continued fractions.
        for(U c:{1ull,2ull})for(U d=1;c*d*d*d<N;d+=2){
            U q=c*d*d*d;
            for(U h=(c==1?2:1);q*h*h<N;h+=(c==1?2:1)){
                ++tried;
                U v=N-q*h*h, x=0;
                if(residues[v%mod] && square(v,x) && gcd(x,N)==1)
                    truth.push_back(x);
            }
        }
        sort(truth.begin(),truth.end());
        truth.erase(unique(truth.begin(),truth.end()),truth.end());
        for(U x:truth)if(verify_right(N+x*x))both.push_back(x);
    }
    trace_left.clear();trace_both.clear();
    if(t==1)orig0::scan(y);
    else orig1::scan(y,t);
    sort(trace_left.begin(),trace_left.end());
    sort(trace_both.begin(),trace_both.end());
    assert(truth==trace_left && both==trace_both);
    out.n++;out.tested+=tried;out.left+=truth.size();out.both+=both.size();
    out.sumx+=accumulate(truth.begin(),truth.end(),0ull);
    if(large)cout<<"control "<<y<<" "<<t<<" "<<N<<" "<<tried<<" "<<truth.size()<<" "<<both.size()<<endl;
}
int main(){
    prepare();
    U y,t;
    Total total[4];
    while(cin>>y>>t)control(y,t,total[(t>1)+2*(t*y*y*y>small_limit)]);
    for(int i=0;i<4;i++){
        auto v=total[i];
        cout<<(i>=2?"large ":"small ")<<(i%2?"mixed ":"pure ")
            <<v.n<<" "<<v.tested<<" "<<v.left<<" "<<v.both<<" "<<v.sumx<<endl;
    }
    cout<<"All direct representation checks match."<<endl;
}
"""

def controls(inputs):
    _,larger,_,extra = inputs
    small = []
    sample = {}
    for y in range(3,LIMIT,2):
        ps,_ = split(y,larger)
        for N in [y**3]+extra.get(y,[]):
            t = N//y**3
            if N<=1001**3:
                small.append((y,t))
                continue
            if t==1:
                category = min(len(ps),3)
            else:
                category = 1 if t>gcd(t,y) else 2 if len(ps)>2 else 3
            key = (t>1,N%8,category)
            sample[key] = max(sample.get(key,(0,0,0)),(N,y,t))
    pairs = small+[(y,t) for N,y,t in sorted(sample.values())]
    print('controls','small',len(small),'large',len(sample),flush=True)
    header = ['#include <bits/stdc++.h>','#include <omp.h>','using namespace std;',
              'using U=uint64_t;','vector<U> trace_left,trace_both;']
    for i,(file,digest) in enumerate([
        ('cornacchia.cpp','e9eb5232486277e88c0d3317877710f65f86e9d33ec48548629a06ac933a9323'),
        ('cubes.cpp','902bb7608deb41b654e0b3e2b8b9e0a85259f2316774b4a00714e5c4b1397389')]):
        data=(HERE/file).read_bytes().replace(b'\r\n',b'\n')
        if sha256(data).hexdigest()!=digest:
            raise RuntimeError('Review the changed source before checking '+file)
        # Instrument only the temporary translation unit. Preserve both tested branches.
        block=data.decode().split('int main(')[0]
        assert block.count('++c.left;')==block.count('++c.both;')==1
        block=block.replace('++c.left;','trace_left.push_back(w);++c.left;')
        block=block.replace('++c.both;','trace_both.push_back(w);++c.both;')
        header.extend(['namespace orig'+str(i)+' {',block,'}'])
    with TemporaryDirectory(dir=HERE) as tmp:
        src=Path(tmp)/'paired_checks.cpp'
        exe=Path(tmp)/'paired_checks'
        src.write_text('\n'.join(header)+'\n'+REFERENCE)
        subprocess.run([os.environ.get('CXX','g++'),'-std=c++17','-O3',
                        '-fopenmp',str(src),'-o',str(exe)],check=True,env=dict(os.environ,TMPDIR=tmp))
        subprocess.run([str(exe)],input=''.join(f'{y} {t}\n' for y,t in pairs),
                       text=True,cwd=tmp,check=True,env=dict(os.environ,OMP_NUM_THREADS='1'))


def upper_square_domain():
    """Compatibility entry point for the independent square-domain checker."""
    from squares_check import domain
    n,powers,blocks=domain()
    print('Y',n,'powers',powers)
    print('lower upper rows pairs')
    for block in blocks:
        print(*block)
    print('unrestricted domain totals',sum(r[2] for r in blocks),sum(r[3] for r in blocks))


if __name__=='__main__':
    if '--upper-square-domain' in sys.argv:
        upper_square_domain()
        sys.exit(0)
    inputs = powers_and_support()
    print('independent mixed count by N = z^3 a^4 b^5',sum(map(len,inputs[-1].values())),flush=True)
    if '--controls-only' not in sys.argv:
        compare(calculate(*inputs))
    if '--counts-only' not in sys.argv:
        controls(inputs)
