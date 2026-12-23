#!/usr/bin/env python3
"""Check coverage, local certificates, and a direct control for the minimum.

Default: verify the saved search logs and repeat Python checks plus direct.cpp.
--full: also run all paired-coefficient and complementary searches, with the
corrected second test when i=2. No logs in the repository are overwritten.
"""
import argparse
import os
from pathlib import Path
from subprocess import check_output, run
import sys
from tempfile import TemporaryDirectory

if not __debug__:
    raise RuntimeError("Use Python without -O.")
here = Path(__file__).resolve().parent
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument('--root', type=Path, default=here.parents[4],
                    help='repository root (containing paper/series)')
parser.add_argument('--full', action='store_true')
args = parser.parse_args()
series = args.root.resolve()/'paper/series'
v6 = series/'v6/Reproduction'
src = v6/'progress'
os.environ.setdefault('OMP_NUM_THREADS', '3')

def lines(name, directory=here):
    return (directory/name).read_text().splitlines()

def ints(line):
    return tuple(map(int, line.split()))

def records(name):
    for line in lines(name+'.log'):
        if line.startswith('HIT '):
            assert name in {'eq','control'} and line == 'HIT 24 1 1 1 5 1'
            continue
        t = line.split()
        assert len(t) % 2 == 0
        yield dict(zip(t[::2], map(int, t[1::2]), strict=True))

def inputs(name):
    return [ints(x) for x in lines(name+'.txt',src)]

def key(row):
    return tuple(row[k] for k in ('d','g','H','K'))

# Check the height-to-domain implication separately from the search.
heights = {}
for line in lines('extend.log'):
    t = line.split()
    if t[0] == 'd':
        d,g,H,q = map(int,(t[1],t[3],t[5],t[-3]))
        assert q < 100000*H and (d,g) not in heights
        heights[d,g] = H
assert set(heights) == {(d,g) for d in range(1,25) for g in (1,4,9) if d%g == 0}
covered = {}
for name in ['initial','even','odd','eq','uniform','control']:
    rows = list(records(name))
    assert [key(row) for row in rows] == inputs(name)
    for row in rows:
        d,g,H,K = key(row)
        assert K<=2**17 and H<=85
        assert row['hits'] == int(d==24 and g==1)
        if name not in {'uniform','control'}:
            assert (d,g) not in covered and H >= heights[d,g]
            covered[d,g] = H,K
assert covered.keys() == heights.keys() and len(covered)==32
assert set(inputs('uniform')) == {(d,g,64,16384) for (d,g),(H,K) in covered.items() if H < 64}
assert inputs('odd64') == [(d,g,64,K) for d,g,H,K in inputs('odd')]
assert lines('eq.log').count('HIT 24 1 1 1 5 1') == 1

tail_groups = dict(initial='initial_tail',even='tail',odd64='odd64',eq='eq_tail',uniform='uniform_tail')
for name,logname in tail_groups.items():
    rows = list(records(logname))
    expected = [(d,g,H,K,f) for d,g,H,K in inputs(name)
                for f in ({1:[1],4:[1,2],9:[1,3]}[g])]
    assert [key(a)+(a['f'],) for a in rows] == expected
    assert all(a['hits']==0 and a['H']<=72 for a in rows)
def integer_columns(text):
    rows = [x.split() for x in text.splitlines()]
    assert all(len(row)==11 for row in rows)
    return [tuple(map(int,row[:-1])) for row in rows]
ends = integer_columns((here/'ends.log').read_text())
assert ends == integer_columns((v6/'oddsteps/ends.log').read_text())
assert [row[:7] for row in ends] == [ints(line) for line in lines('odd_count.log')]
assert [(r[0],1,r[1],r[2]) for r in ends] == inputs('odd')
assert all(row[-2:] == (0,0) for row in ends)
assert sum(row[6] for row in ends)==7889905706
for name in ('initial','even','odd','eq','control','uniform',*tail_groups.values()):
    assert lines(name+'.log') == lines(name+'.log',src)
print('32 height rows, all finite domains, independent 64-bit coverage and equality confirmed.', flush=True)

def call(cmd, log, inp=None):
    data = None if inp is None else (src/(inp+'.txt')).read_bytes()
    result = check_output(cmd,cwd=src,input=data)
    assert result == (here/(log+'.log')).read_bytes(), log
    print('verified',log,flush=True)

for program, log, params in (
        (src/'bounds.py','bounds',[]),
        (src/'extend.py','extend',[]),
        (series/'v8/Reproduction/progress/transfer.py','transfer',[]),
        (src/'audit.py','audit',[]),
        (src/'audit.py','uniform_audit',['--uniform']),
        (src/'odd_count.py','odd_count',[here/'ends.log']),
        (src/'equality.py','equality',[]),
        (here/'affine.py','affine',[])):
    call([sys.executable,'-B',program,*params],log)

with TemporaryDirectory() as work:
    def compile_cpp(file):
        exe = Path(work)/file.stem
        run(['g++','-std=c++17','-O3','-march=native','-fopenmp',file,'-o',exe],check=True)
        return exe
    call([compile_cpp(here/'direct.cpp')],'direct')
    tail = compile_cpp(here/'tail_checked.cpp')
    # At the upper endpoint 125, the lower term 81 passes, the centre 103 fails.
    small = check_output([tail],input=b'22 1 16 4\n')
    assert small == (here/'control_tail.log').read_bytes()
    control, = records('control_tail')
    assert (control['pass'],control['hits']) == (1,0)
    print('verified negative control at step 22',flush=True)
    if args.full:
        pairs = compile_cpp(src/'pairs.cpp')
        for group in ('control','initial','even','odd','uniform'):
            call([pairs],group,group)
        call([compile_cpp(src/'eq.cpp')],'eq','eq')
        for name,logname in tail_groups.items():
            call([tail],logname,name)
        large = compile_cpp(v6/'oddsteps/ends.cpp')
        for (d,g,H,K), target in zip(inputs('odd'),ends,strict=True):
            out = check_output([large,str(d),str(H),str(K)],text=True)
            assert integer_columns(out) == [target]
            print('verified endpoints',d,flush=True)
print('Full search replay passed.' if args.full else 'Saved logs and controls passed. Full searches require --full.')
