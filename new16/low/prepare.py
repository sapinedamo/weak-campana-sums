"""Write the packed CUDA domains. Run from this script's directory."""
from rows import *
def prepare(bit,sign,inputs):
    fname=Path(f'grid_{bit}_{sign}.bin')
    tmp=fname.with_suffix('.tmp')
    counts=[0]*5
    dig=hashlib.sha256()
    with tmp.open('wb') as out:
        for row in ranges(bit,sign,inputs):
            C,W,l,h=row
            counts[0]+=1
            counts[1]+=(h-l+1)//2
            counts[2]=max(counts[2],W.bit_length())
            counts[3]=max(counts[3],h)
            counts[4]=max(counts[4],(W*(h-1)**4+C).bit_length())
            raw=encode(row)
            dig.update(raw)
            out.write(raw)
    tmp.replace(fname)
    print('box',bit,sign,*counts,dig.hexdigest(),flush=True)
if __name__=='__main__':
    inputs=source()
    for bit in range(81,85):
        for sign in (-1,1):
            prepare(bit,sign,inputs)
