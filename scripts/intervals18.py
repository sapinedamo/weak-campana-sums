"""Check both R18 sources and regenerate the two README interval tables."""
import csv, io, re, sys
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
def table(name):
    src=(ROOT/'paper'/(name+'_R18.tex')).read_text()
    marker=r'$(2,4,6)$&$C-A,\ m=0$'
    rows=(marker+src.split(marker,1)[1].split(r'\bottomrule',1)[0]).splitlines()
    assert len(rows)==14
    out=[]
    for row in rows:
        sig,case,a,b=row.strip().split(r'\\')[0].replace('$','').replace(r'\varnothing','∅').replace(r'\ ',' ').split('&')
        if sig: signature=sig
        if b=='=':b=a
        for x in (a,b): assert x=='∅' or re.fullmatch(r'\[\d+(?:\.\d+)?,\d+(?:\.\d+)?\)',x)
        out.append([signature,case.replace('-','−'),a,b])
    return out,src

def render(data,signed):
    cols=[0,1,2+signed,4+signed,6+signed,8+signed,10+signed]
    lines=['| Signature | Case | R14 | R15 | R16 | R17 | R18 |','| --- | --- | --- | --- | --- | --- | --- |']
    for row in data[1:]:
        vals=[row[i] for i in cols]
        if vals[-1]!=vals[-2]:vals[-1]='**'+vals[-1]+'**'
        lines.append('| '+' | '.join(vals)+' |')
    return '\n'.join(lines)

if __name__=='__main__':
    rows,ms=table('Weak_Campana_Sums')
    chart,mp=table('Campana_Map')
    assert chart==rows
    for part in ('six','paired','seven','lower','top','large'):
        assert (ROOT/'new17'/part/'section.tex').read_text().strip() in ms,part
    assert (ROOT/'new17/six/post.tex').read_text().strip() in ms
    for part in ('direct','odd','reverse','gpu','five'):
        assert (ROOT/'new18'/part/'section.tex').read_text().strip() in ms,part
    assert all(tag not in ms for tag in ('RETURNLAST','GOODLAST','RETURNM','RETURNN'))
    assert 'PENDING' not in ms and r'\text{pending}' not in ms
    for start,stop in [(r'\definecolor{cydeep}',r'\end{tikzpicture}'),(r'\definecolor{inkeleven}',r'\end{tikzpicture}')]:
        plot=mp[mp.index(start):].split(stop,1)[0]+stop
        assert plot in ms
    assert rows[0][2:]==['[86,106)','[87,106)']
    assert '87 with $S$' in plot
    for row in rows:
        if row[2]=='∅':continue
        left,right=row[2][1:-1].split(',')
        signed='0' if row[3]==row[2] or row==rows[0] else ('1' if row[3]=='∅' else row[3].split(',')[1][:-1])
        assert '/'+left+'/'+right+'/'+signed in plot,row
    blockstart=r'\node[anchor=west,font=\sffamily\small\bfseries,inner sep=0pt] at (.04,3.84)'
    assert mp[mp.index(blockstart):].split(stop,1)[0] in ms
    old=list(csv.reader((ROOT/'data/intervals_R17.csv').read_text().splitlines()))
    assert [r[:2] for r in old[1:]]==[r[:2] for r in rows]
    data=[old[0]+['R18_without_S','R18_with_S']]+[a+b[-2:] for a,b in zip(old[1:],rows)]
    f=io.StringIO()
    csv.writer(f,lineterminator='\n').writerows(data)
    dst=ROOT/'data/intervals_R18.csv'
    md=ROOT/'README.md'
    text=md.read_text()
    for signed,name in [(1,'with-S'),(0,'without-S')]:
        start,stop='<!-- '+name+' -->','<!-- end-'+name+' -->'
        assert text.count(start)==text.count(stop)==1
        text=text[:text.index(start)+len(start)]+'\n\n'+render(data,signed)+'\n\n'+text[text.index(stop):]
    if '--emit' in sys.argv:
        dst.write_text(f.getvalue())
        md.write_text(text)
    assert dst.read_text()==f.getvalue() and text==md.read_text()
    print('R18 manuscript and map agree on 14 rows, 2 plots and both README comparisons. All R18 proof fragments match.')
