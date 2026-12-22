"""Bounds that follow solely from the high-height analytic inequalities."""
import sys
sys.dont_write_bytecode=True
from refine import profiles, F, real, M, lg
if not __debug__:raise RuntimeError('Enable assertions')
def bounds(profs):
    s,q,c,a,o,t=profs[0]
    assert min(o[e] for e in o if 5<e<200000)==o[6]
    assert 6*o[200000]>=o[6] and 6*q>=o[6] and s<q
    assert t[5]<min(t[e] for e in t if e>5)==t[7]
    for three in (False,True):
        mini=min(t[7]*lg(3).lo,6*q*lg(3).lo,o[6]*lg(5).lo)
        if three:mini=min(t[7]*lg(3).lo,t[5]*lg(3).lo+o[6]*lg(5).lo)
        for side,V in [('C',c),('A',a)]:
            d=27 if three and side=='A' else 36
            assert real(d*100)<=(2011000 if d==27 else 2002000)
            upper=((q-s)*F('149.212')+V+real(d*100)-mini)/q
            assert upper>d
            lower=(s*F('144.06')-V-real(1621)+(t[5]*lg(3).lo if three else 0))/q
            print(side,'3|A required',three,'d <',-((-1000*upper)//1)/1000,
                  'log2(C_5) >',(1000*lower//1)/1000)
if __name__=='__main__':bounds(profiles())
