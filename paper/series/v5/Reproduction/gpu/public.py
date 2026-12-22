"""Use the checked public prime source with the same device filters. Pass one input filename."""
from pathlib import Path
import sys
assert len(sys.argv)==2 and __debug__
f=Path('sums.py' if sys.argv[1].endswith('sums.txt') else 'split5.py')
a,b=f.read_text().split('# PRIME SOURCE')
code=a+"pp=reference(u)\nlog('primes',len(pp),'public reference')\n"+b.split('# END SOURCE')[1]
exec(compile(code,str(f),'exec'),dict(__file__=str(f),__name__='__main__'))
