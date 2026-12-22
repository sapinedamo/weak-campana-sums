"""Reconcile all signed scans with the analytic pair list."""
import sys, re, csv, gzip
sys.dont_write_bytecode=True
from refine import HERE,OUTPUT,profiles,feasible,stat,F,M,real

def residues(m,n,sgn):
    tests=[0,0,0]
    squares={k*k%25 for k in range(25)}
    for a in (1,7,18,24):
        for c in (1,7,18,24):
            A=m*a%25
            C=n*c%25
            if (A+sgn*C)%25 not in squares: continue
            tests[0]+=1
            if sgn*A*pow(C,-1,25)%25 in (1,2,13): continue
            tests[1]+=1
            if (A+sgn*C)%5: tests[2]+=1
    return tests

def main():
    with gzip.open(HERE/'refined.csv.gz','rt') as f:
        src=csv.reader(f);next(src)
        data=[(s,*map(int,r)) for s,*r in src]
    profs=profiles()
    remain=[]
    print("Projection fields: factors, coefficients, largest coefficient product, X_count, Y_count, a_A=1, a_C=1, both>1")
    for side,cap in [('C',63),('A',52)]:
        rows=[r for r in data if r[0]==side]
        tests=[r for r in rows if r[1]*r[2]>=2**cap]
        checks=[('evenC',63,1,111)] if side=='C' else [
            ('evenA',53,1,24),('evenA52',52,1,19),('evenA729',52,729,6)]
        imported={}
        if side=='C':
            mixed=(HERE/'mixed.log').read_text().splitlines()
            assert len(mixed)==36
            for j in range(0,len(mixed),4):
                tag,y=mixed[j].split()
                assert tag=='Y'
                y=int(y)
                assert y>1
                label=f'Y{y}'
                imported[label]=mixed[j+1:j+4]
                checks.append((label,63,y,sum(r[2]==y for r in tests)))
        done=[]
        counts=[0]*5
        for label,k,den,number in checks:
            tested=[r for r in rows if r[2]==den and 2**k<=r[1]*r[2]<2**(k+1)]
            assert len(tested)==number>0
            done+=tested
            lines=imported[label] if label in imported else (HERE/(label+'.log')).read_text().splitlines()
            assert lines[0]==f'{side} {k} {k+1} factors {number}'
            assert len(lines)==3 and re.fullmatch(r'windows SHA256 [0-9a-f]{64}',lines[1])
            assert re.fullmatch(r'windows \d+, signed values \d+, mask survivors \d+, checksum \d+, GMP checks \d+, squares 0',lines[2])
            w,b,c,checksum,g,num=map(int,re.findall(r'\d+',lines[2]))
            counts=[x+y for x,y in zip(counts,[w,b,c,g,num])]
        print(side,'windows, signed values, masks, GMP checks, squares',*counts)
        assert sorted(done)==sorted(tests)
        keep=[r for r in rows if r not in tests]
        remain+=keep
        print(side,'tested',len(tests),'remaining',stat(keep))
        for floor in ['144.06','148.242','149.20']:
            row=[r for r in keep if floor=='144.06' or feasible(r,profs,F(floor),F('149.212'),False)]
            three=[r for r in row if feasible(r,profs,F(floor),F('149.212'),True)]
            print('height',floor,'all',stat(row),'3|A',stat(three))
            unit={(m,n) for s,x,y,m,n in row if (x*y)%5}
            counts=[residues(m,n,1) for m,n in unit]
            assert counts==[residues(m,n,-1) for m,n in unit]
            print('unit pairs and columns I,II,III',len(unit),*[sum(z) for z in zip(*counts)])
        print('F upper at 16.21, millionths',real(1621))
        best=-1
        for i,(s,q,c,a,o,t) in enumerate(profs,1):
            v=c if side=='C' else a
            assert all(6*o[e]>=e*o[6] for e in o if 5<e<200000)
            assert 6*o[200000]>=o[6]
            assert all(6*t[e]>=e*o[6] for e in t if e>5)
            assert 6*q>o[6]
            h=F('144.06')
            bound=(h-cap+(s*h+F(o[6]*cap,6)-v-real(1621))/q)/5
            if bound>best:best=bound;idx=i
        print('log2(uv) >', (best*1000//1)/1000,'via row',idx)
    out='even_input,X,Y,a_A,a_C\n'+''.join(','.join(map(str,r))+'\n' for r in remain)
    (OUTPUT/'remaining.csv.gz').write_bytes(gzip.compress(out.encode(),mtime=0))

if __name__=='__main__':main()
