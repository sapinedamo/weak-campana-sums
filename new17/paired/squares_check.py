"""Independent domain, mask and log checks for the unrestricted squares.cpp run.

Run with --domain-only while the main log is absent or incomplete. Use
--rebuild-masks to regenerate the independent mask reference with a C++17 compiler.
Otherwise the recorded masks are checked by their SHA-256 digest.
"""
import argparse
import hashlib
import os
import subprocess
import tempfile
from bisect import bisect_right
from math import gcd, isqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent
LOW, HIGH = 289560,311744
CUTS = (3,5,7,11,21,51,201,1001,10001,HIGH)
SOURCE_SHA = '0cf80b513005f35544ff02ddcf1e8befe1687637bf1a81b50bdb5fd56044d226'
REFERENCE_SHA = 'ae56ff28addda3dba377184a57378a2232fb251b23b78aab79913c4e22726768'
if not __debug__:
    raise RuntimeError('Use Python with assertions enabled')


def residues(k):
    # Enumerate all odd classes and exclude precisely order one at three.
    classes = tuple(u for u in range(1,18,2)
                    if gcd((k**3*u*u)**2-1,9)!=3)
    if k%3:
        assert classes == (1,3,9,15,17)
    else:
        assert classes == tuple(range(1,18,2))
    return classes


def domain():
    assert (LOW-1)**6000 < 1<<108861 < (LOW+1)**6000
    assert (HIGH-1)**12 < 1<<219 < HIGH**12
    ok = bytearray([1])*HIGH
    for d in range(3,isqrt(HIGH)+1,2):
        ok[d*d::d*d]=bytes(len(ok[d*d::d*d]))
    Y=[y**3 for y in range(LOW+1,HIGH,2) if ok[y] and y%3]
    powers=sum((isqrt((HIGH**3-1)//(b**3))+1)//2
               for b in range(1,HIGH,2) if ok[b])
    assert (len(Y),powers)==(6745,139619639)
    classes={k:residues(k) for k in range(9)}
    prefixes={k:[bisect_right(r,j) for j in range(18)] for k,r in classes.items()}
    blocks=[]
    for a,b in zip(CUTS,CUTS[1:]):
        rows=tried=0
        for k in range(a,b,2):
            if not ok[k]:
                continue
            K=k**3
            r=classes[k%9]
            pre=prefixes[k%9]
            def count(v):
                top=isqrt((v-1)//K)
                whole,part=divmod(top,18)
                return whole*len(r)+pre[part]
            u=isqrt((Y[-1]-1)//K)
            rows+=count(Y[-1])
            if u>len(Y):
                tried+=sum(map(count,Y))
            else:
                tried+=sum(len(Y)-bisect_right(Y,K*z*z)
                           for x in r for z in range(x,u+1,18))
        blocks.append((a,b,rows,tried))
    assert sum(z[2] for z in blocks)==39260441
    assert sum(z[3] for z in blocks)==250851837672
    return len(Y),powers,blocks


MASK_SOURCE = r"""
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <numeric>
#include <vector>
using U=std::uint64_t;
constexpr int Lo=289560,Hi=311744;
constexpr U Cap=U(Hi)*Hi*Hi;
constexpr int cut[]={3,5,7,11,21,51,201,1001,10001,Hi};
constexpr int primes[]={5,7,11,13,17,19,23,29,31,37,41,43};
constexpr int words=(6745+63)/64;
using Row=std::array<U,words>;
std::vector<Row> forbidden[12];
std::vector<U> Y;
bool bad[Hi];

void make_bitmaps(){
    // Four disjoint odd residue classes. The low three bits of b^3 z^2
    // equal those of b. Count distinct keys inside each class separately.
    U amount=0,used=0;
    for(U a=1;a<8;a+=2){
        std::vector<U> table(U(1)<<25);
        for(U b=a;b<Hi;b+=8)if(!bad[b]){
            U c=b*b*b;
            for(U z=1;c*z*z<Cap;z+=2){
                U v=c*z*z;
                U key=(v>>3)&0x7fffffff;
                table[key/64]|=U(1)<<(key%64);
                ++amount;
            }
        }
        for(U w:table)used+=__builtin_popcountll(w);
    }
    std::printf("powers %llu unique %llu\n",(unsigned long long)amount,(unsigned long long)used);
    std::fflush(stdout);
}

void make_masks(){
    // Reverse the input order. Mark forbidden T classes by constructing
    // lifts of +N and -N modulo p. The original code uses acceptance masks.
    for(int y=Hi-1;y>Lo;y-=2)if(!bad[y] && y%3)Y.push_back(U(y)*y*y);
    assert(Y.size()==6745);
    for(int i=0;i<12;++i){
        int p=primes[i],pp=p*p;
        forbidden[i].resize(pp);
        for(int j=0;j<int(Y.size());++j){
            int b=Y[j]%pp;
            auto flag=[&](int a){forbidden[i][a][j/64]|=U(1)<<(j%64);};
            if(b%p==0){
                for(int a=0;a<pp;a+=p)flag(a);
            }else{
                for(int h=1;h<p;++h){
                    flag((b+h*p)%pp);
                    flag((pp-b+h*p)%pp);
                }
            }
        }
        for(int a=0;a<pp;++a)for(int j=0;j<int(Y.size());++j){
            int b=Y[j]%pp;
            bool reject=(!(a%p) && !(b%p)) ||
                        (std::gcd(a-b,pp)==p) || (std::gcd(a+b,pp)==p);
            assert(((forbidden[i][a][j/64]>>(j%64))&1)==reject);
        }
    }
}

void calculate(int low,int high){
    U rows=0,pairs=0,live=0;
    for(U k=low;k<U(high);k+=2)if(!bad[k]){
        U K=k*k*k;
        int length=int(Y.size());
        for(U u=1;K*u*u<Y.front();u+=2){
            U T=K*u*u;
            if(std::gcd((T%9)*(T%9)+8,U(9))==3)continue;
            while(length && Y[length-1]<=T)--length;
            assert(length>0);
            ++rows;pairs+=length;
            const U *set[12];
            for(int i=0;i<12;++i)set[i]=forbidden[i][T%(primes[i]*primes[i])].data();
            int count=0;
            for(int j=0;j<(length+63)/64;++j){
                U reject=set[0][j]|set[1][j]|set[2][j]|set[3][j]|set[4][j]|set[5][j]|
                         set[6][j]|set[7][j]|set[8][j]|set[9][j]|set[10][j]|set[11][j];
                if(j==length/64)reject&=(U(1)<<(length%64))-1;
                count+=__builtin_popcountll(reject);
            }
            live+=length-count;
        }
    }
    std::printf("%d %d %llu %llu %llu\n",low,high,(unsigned long long)rows,
                (unsigned long long)pairs,(unsigned long long)live);
    std::fflush(stdout);
}
int main(){
    for(int i=3;i*i<Hi;i+=2)for(int j=i*i;j<Hi;j+=2*i*i)bad[j]=true;
    make_bitmaps();
    make_masks();
    for(int i=0;i<9;++i)calculate(cut[i],cut[i+1]);
}
"""


def rebuild():
    with tempfile.TemporaryDirectory(dir=HERE) as folder:
        src=Path(folder)/'masks.cpp'
        exe=Path(folder)/'masks'
        src.write_text(MASK_SOURCE)
        subprocess.run([os.environ.get('CXX','g++'),'-O3','-march=native','-std=c++17',
                        str(src),'-o',str(exe)],check=True,env=dict(os.environ,TMPDIR=folder))
        return subprocess.check_output([str(exe)],cwd=folder)


def local_checks():
    # Derive the modulus 18 classes separately for every possible y,k.
    for y in range(1,18,2):
        if y%3==0:
            continue
        for k in range(1,18,2):
            for u in range(1,18,2):
                T=k**3*u*u
                N=y**3
                keep=(gcd(N-T,9)!=3 and gcd(N+T,9)!=3)
                assert keep==(u in residues(k%9))==(T%3==0 or T%9 in (1,8))
    for N in range(3,256,2):
        for T in range(1,N,2):
            V=N-T if (N^T)&2 else N+T
            assert V%4==2 and (2*N-V)%4==0 and V//2<N
    primes=[p for p in range(3,4097,2) if all(p%d for d in range(3,isqrt(p)+1,2))]
    q=1<<64
    table=[]
    for p in primes:
        inv=p
        for _ in range(6):
            inv=inv*(2-p*inv)%q
        threshold=(q-1)//p
        assert inv*p%q==1
        for n in (0,1,p-1,p,p+1,p*p,threshold*p,(1<<60)-1,q-1):
            v=n*inv%q
            assert (v<=threshold)==(n%p==0)
            if v<=threshold:
                assert v==n//p
        table.append((inv,threshold))

    def trial(n):
        n//=n&-n
        for inv,threshold in table:
            value=n*inv%q
            if value>threshold:
                continue
            n=value*inv%q
            if n>threshold:
                return False
            while (value:=n*inv%q)<=threshold:
                n=value
        if isqrt(n)**2==n:
            return True
        a,b=0,1<<20
        while b-a>1:
            m=(a+b)//2
            if m**3<=n:
                a=m
            else:
                b=m
        return a**3==n

    selected=(3,5,43,4093,4099,8191,65537,1000003)
    assert all(all(p%d for d in range(2,isqrt(p)+1)) for p in selected)
    checked=0
    for p in selected:
        for r in selected:
            if p>=r:
                continue
            for e in range(9):
                for f in range(9):
                    n=2*p**e*r**f
                    if n<1<<60:
                        assert trial(n)==(e!=1 and f!=1)
                        checked+=1
    return len(primes),checked


def verify_masks(data,blocks,powers):
    assert hashlib.sha256(data).hexdigest()==REFERENCE_SHA
    lines=data.decode().splitlines()
    assert lines[0].split()==['powers',str(powers),'unique','139324666']
    masks=[tuple(map(int,v.split())) for v in lines[1:]]
    assert len(masks)==len(blocks)==9
    for d,b in zip(masks,blocks):
        assert len(d)==5 and d[:4]==b and 0<d[4]<=d[3]
    return masks


def match_log(path,ny,powers,masks,prefix):
    raw=path.read_bytes()
    assert raw.endswith(b'\n'), 'Last log line is incomplete'
    lines=[r.split() for r in raw.decode().splitlines() if r.strip()]
    assert lines, 'Empty square-search transcript'
    assert lines[0]==['Y','inputs',str(ny),'powers',str(powers),'bits','139324666']
    assert not any(r[0]=='primitive' for r in lines[1:]),'Transcript reports a primitive candidate'
    assert len(lines)-1<=len(masks)
    if not prefix:
        assert len(lines)==len(masks)+1,'Incomplete transcript. Use --domain-only or --check-prefix.'
    result=[]
    for line,want in zip(lines[1:],masks):
        values=tuple(map(int,line))
        assert len(values)==9 and values[:5]==want,(values,want)
        assert all(0<=v<1<<64 for v in values)
        assert values[3]>=values[4]>=values[5]>=values[6]>=values[7]>=values[8]==0
        result.append(values[2:])
    print('log SHA-256',hashlib.sha256(raw).hexdigest())
    print('matched completed intervals',len(result),'of',len(masks))
    if result:
        print('recorded rows pairs pass marked good both primitive',*map(sum,zip(*result)))
    if len(result)<len(masks):
        print('Partial transcript. No conclusion on the complete run.')


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    mode=parser.add_mutually_exclusive_group()
    mode.add_argument('--domain-only',action='store_true',help='Ignore the main scan log.')
    mode.add_argument('--check-prefix',action='store_true',help='Permit a log containing only the first blocks.')
    parser.add_argument('--rebuild-masks',action='store_true',help='Rebuild all prefilter counts in C++17.')
    parser.add_argument('--log',type=Path,default=HERE/'squares.log')
    args=parser.parse_args()
    digest=hashlib.sha256((HERE/'squares.cpp').read_bytes().replace(b'\r\n',b'\n')).hexdigest()
    assert digest==SOURCE_SHA,'Review the source changes before checking this run.'
    print('reviewed source',digest)
    ny,powers,blocks=domain()
    print('Y inputs',ny,'powers',powers)
    print('inverse controls and prime-power cases',*local_checks())
    ref=(HERE/'squares_masks.log').read_bytes().replace(b'\r\n',b'\n')
    if args.rebuild_masks:
        assert rebuild()==ref
        print('Independent mask rebuild matches the reference.')
    masks=verify_masks(ref,blocks,powers)
    print('lower upper rows pairs pass')
    for record in masks:
        print(*record)
    print('domain totals',*map(sum,zip(*(r[2:] for r in masks))))
    if not args.domain_only:
        match_log(args.log,ny,powers,masks,args.check_prefix)


if __name__=='__main__':
    main()
