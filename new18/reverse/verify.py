"""Fast checks on saved CPU counts and independent enumeration logs."""
from pathlib import Path

if not __debug__:
    raise RuntimeError('keep assertions enabled')
base=Path(__file__).resolve().parent
def lines(name):
    return (base/(name+'.log')).read_text().splitlines()
def ints(row):
    return [int(w) for w in row.split() if w.isdigit()]
def colsum(rows):
    return [sum(col) for col in zip(*rows)]

def main():
    projection=lines('projection')
    assert all(word in projection[0] for word in ('81745','25860','23833','26237','157675','2205'))
    assert 81745+25860+23833+26237==157675
    bytag={}
    for row in projection[2:12]:
        tag,m,h=row.split()
        assert (int(m)**1024).bit_length()==int(h)
        bytag[tag]=int(h)
    assert bytag['div3']*1000<=100133*1024 and bytag['square']<104*1024
    total=list(map(int,projection[13].split()[1:]))
    forced=list(map(int,projection[14].split()[1:]))
    assert len(total)==len(forced)==23
    assert (sum(total),sum(forced))==(157675,2205)
    assert total[0]==4555 and forced[0]==37 and forced[-3:]==[0,0,0]
    assert sum(total[-3:])==24774
    audit=lines('audit')
    old=(base/'../../new17/six/exports.log').read_text().splitlines()[-1].split()
    assert audit[0].split()[-1]==old[-1] and int(old[1])==165738
    assert ints(audit[3])==[165738,165738-sum(total),sum(forced)]
    assert ints(audit[4])==[10864827731]
    for n in range(3):
        assert ints(audit[5+n])==[87+n,sum(total[n+1:])-sum(forced[n+1:]),ints(projection[16+n])[-1]]
        assert ints(audit[8+n])==[106+n,total[n+20]]
    assert ints(audit[5])==[87,150952,105455]
    print('Projected',sum(total),'forced',sum(forced),'overlap with first band',forced[0])
    recount=lines('recount')
    assert len(recount)==31
    low=ints(recount[0])
    assert low==[86,4806710,2915467,13305127289,4125156867]
    assert forced[0]+sum(forced[1:])==2205
    assert 81745+25860-2150==105455
    for ep,head in zip((106,107,108),(208064,233544,262144)):
        assert (head-1)**6<1<<ep<=head**6
    assert 289559**6000<1<<108861<=289560**6000
    split=[]
    for j,ep in enumerate((106,107,108)):
        saved=lines(str(ep))
        reference=recount[1+10*j:11+10*j]
        assert len(saved)==len(reference)==10
        a,b,c=ints(saved[0])
        assert [ep,a,b]==ints(reference[0]) and a==total[20+j] and 0<c<=b
        prev=3
        rows=[]
        for u,v in zip(saved[1:],reference[1:]):
            row=ints(u)
            assert len(row)==9 and row[:4]==ints(v)
            assert row[0]==prev<row[1] and row[2]<=row[3]
            assert row[3:]==sorted(row[3:],reverse=True) and row[-1]==0
            prev=row[1]
            rows.append(row[2:])
        assert prev==(233544,262144,289560)[j]
        split.append(colsum(rows))
        print('Square A, height',ep,'rows and successive counts',*split[-1])
    print('Square A totals',*colsum(split))
    tests=[]
    for fname,mode,classes in [('low86',86,[(1,3014,low[1],low[3]),(3,1541,low[2],low[4])]),
                               ('forced',0,[(1,2205,0,ints(audit[4])[0])])]:
        log=lines(fname)
        assert len(log)==6+2*len(classes)
        assert ints(log[0])==[22943 if mode else 324831]
        assert ints(log[1])==[50000,236] and ints(log[2])==[20000,20000,131]
        assert ints(log[3])==[25000,25000] and ints(log[4])==[mode]
        values=[]
        for i,(r,n,a,pairs) in enumerate(classes):
            assert ints(log[5+2*i])==[r,n,a]
            row=ints(log[6+2*i])
            assert len(row)==4 and row[0]==pairs and row[-1]==0
            assert row==sorted(row,reverse=True)
            values.append(row)
        assert colsum(values)==ints(log[-1])
        tests.append(colsum(values))
        print(fname,'positions after-masks powerful primitive',*tests[-1])
    assert tests[0][0]==17430284156
    for j in range(4):
        high=sum(total[j+20:])
        assert ints(audit[11+j])==[106+j,150952-high,105455-high]
        print('At joint upper cut',106+j if j<3 else 108.861,
              'remaining C',150952-high,'squares',105455-high)
if __name__=='__main__':main()
