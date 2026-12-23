"""Launch the same CUDA computation with the independent prime table."""
from pathlib import Path
p=Path('fifth.py')
start,rest=p.read_text().split('# PRIME SOURCE')
code=start+"pp=reference(u)\nlog('prime list by independent sieve',len(pp))\n"+rest.split('# END SOURCE')[1]
exec(compile(code,str(p),'exec'),dict(__file__=str(p),__name__='__main__'))
