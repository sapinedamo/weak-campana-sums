"""Validate the exported C lists and hash them without writing large archives."""
from hashlib import sha256
from math import isqrt
from pathlib import Path
from subprocess import Popen,PIPE
import sys
assert __debug__
def upper_thousandth(k):
    # Largest positive integer z with z^1000 < 2^k.
    lo=0
    hi=2<<(k//1000)
    while lo+1<hi:
        m=(lo+hi)//2
        if m**1000<1<<k:lo=m
        else:hi=m
    assert lo**1000<1<<k<=(lo+1)**1000
    return lo
for record in Path('post_counts.log').read_text().splitlines():
    b,_,_,kept,exc,square,both,high=map(int,record.split())
    upper=upper_thousandth([137910,118180,111880,114360,108861][b])
    extra=upper_thousandth([130070,110390,108520,105730,108861][b])
    lower=1<<[0,0,75,7,86][b]
    digest=sha256()
    num=ex=sq=pair=tall=0
    with open('cases.txt','rb') as stream:
        with Popen([sys.argv[1],str(b)],stdin=stream,stdout=PIPE) as proc:
            for line in proc.stdout:
                digest.update(line)
                value,flag=map(int,line.split())
                assert lower<=value<=upper and flag in (0,1)
                assert (value&-value)==(128 if b==3 else 1)
                if flag:assert value<=extra and b<4
                if not flag and b in (0,1):assert value%4==(3 if b==1 else 1)
                root=isqrt(value)
                if root**2==value:
                    sq+=1
                    if b<4 and not flag:pair+=1
                if b==4 and value>=2**106:tall+=1
                num+=1
                ex+=flag
            assert proc.wait()==0
    assert (num,ex,sq,pair,tall)==(kept,exc,square,both,high)
    print(b,num,ex,sq,pair,tall,digest.hexdigest(),flush=True)
