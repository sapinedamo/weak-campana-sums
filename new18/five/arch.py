"""A refined radius grid for the two high-ratio branches."""
import sys
sys.dont_write_bytecode=True
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'new17'/'large'))
import mesh as m
m.n=131072
m.X=m.grid(m.n)
for r in [388,453]:
 for l,u in [(-r,0),(0,r)]:
    x,t=m.run(*m.maps(5),l,u,24,8)
    print('Forward',r,l,u,24,8,x,float(t),flush=True)
