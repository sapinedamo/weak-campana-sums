"""Rebuild the seven-full host tests from a checkout. Optional full CPU mode.
Python 3.10+, NumPy and SymPy. Full mode also needs GNU C++17 and GMP.
"""
from pathlib import Path
from tempfile import TemporaryDirectory
import subprocess, csv, sys, hashlib, shutil, argparse
if not __debug__:raise SystemExit('Enable assertions')
here=Path(__file__).resolve().parent
ap=argparse.ArgumentParser(description=__doc__)
ap.add_argument('--root',type=Path,default=here.parents[4])
ap.add_argument('--full',action='store_true')
arg=ap.parse_args()
root=arg.root.resolve()
py=[sys.executable,'-B']
jobs=[
 ('paper/series/v10/Reproduction/seven','replay','replay',[]),
 ('new16/low','rows','rows',[]),('new16/middle','middle','middle',['93']),
 ('new16/middle','reflected','reflected',[]),('new16/pure','tailrows','tailrows',[]),
 ('new16/upper','recount','recount',[]),('new17/seven','partner_audit','partner_audit',[]),
 ('new17/seven','kernel_audit','kernel_audit',[])]
def sha(b):return hashlib.sha256(b).hexdigest()
def captured(cmd,cwd,stdin=None):
    return subprocess.check_output(cmd,cwd=cwd,input=stdin)
def match(folder,script,log,actual,recorded=None):
    if recorded is None:recorded=(root/folder/(log+'.log')).read_bytes()
    assert actual==recorded,script
    print(folder,script,log,sha(actual),flush=True)
for folder,script,log,flags in jobs:
    d=root/folder
    logdata=(d/(log+'.log')).read_bytes()
    actual=captured([*py,script+'.py',*flags],d) if arg.full else logdata
    match(folder,script,log,actual)
folder='new17/nonprimitive'
with TemporaryDirectory() as wd:
    dest=Path(wd)
    for name in ('new15','new17'):shutil.copytree(root/name,dest/name)
    d=dest/folder
    if arg.full:
        output=captured([*py,'domains.py'],d)
        match(folder,'domains','domains',output)
        cases=(d/'domains.csv').read_bytes()
        for program,log in [('mask_audit','masks'),('cross','hits')]:
            subprocess.run(['g++','-O3','-std=c++17','-march=native',program+'.cpp','-lgmp','-o',str(d/program)],check=True,cwd=d)
            result=captured([str(d/program)],d,cases)
            match(folder,program,log,result)
    else:
        for program,log in [('domains','domains'),('mask_audit','masks'),('cross','hits')]:
            match(folder,program,log,(d/(log+'.log')).read_bytes())
    # Independent factorization and localization use the recorded hits.
    result=captured([*py,'verify.py'],d)
    match(folder,'verify','verifyhits',result,(here/'verifyhits.log').read_bytes())
