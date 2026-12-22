"""Rebuild all job digests and signed counts without running the C++ masks."""
import hashlib
import sys
sys.dont_write_bytecode=True
from refine import HERE, profiles
from tail import jobs

def verify(side,level,y,lines,profs):
    digest=hashlib.sha256()
    step,offset=(4,2) if side=='C' else (8,1)
    total=windows=0
    for job in jobs(side,level,level+1,profs,y):
        digest.update(job)
        m,u,lo,hi=map(int,job.split())
        windows+=1
        total+=(hi-offset)//step-(lo-1-offset)//step
        total+=(-lo-offset)//step-(-hi-1-offset)//step
    assert lines[1]=='windows SHA256 '+digest.hexdigest()
    assert lines[2].startswith(f'windows {windows}, signed values {total},')
    print(side,level,y,windows,total,flush=True)

def main():
    profs=profiles()
    for tag,side,k,y in [('evenA','A',53,1),('evenA52','A',52,1),('evenA729','A',52,729),('evenC','C',63,1)]:
        verify(side,k,y,(HERE/(tag+'.log')).read_text().splitlines(),profs)
    mixed=(HERE/'mixed.log').read_text().splitlines()
    assert len(mixed)==36
    for i in range(0,len(mixed),4):
        verify('C',63,int(mixed[i].split()[1]),mixed[i+1:i+4],profs)
if __name__=='__main__':main()
