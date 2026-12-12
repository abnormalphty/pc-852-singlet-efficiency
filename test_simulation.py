#!/usr/bin/env python3
"""Numerical sampler regressions. Requires NumPy, makes no proof decisions."""
from pathlib import Path
import math
import sys
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parent))
import simulate as sim

def check(ok,why):
    if not ok:raise ArithmeticError(why)

def main():
    data=sim.cache()
    rng=np.random.default_rng(852)
    x=np.array([0.,0.,1.])
    trials=25000
    total=0
    worst=0.
    # Inspect rare branches directly. Random trace lengths need not include
    # a sample of the small reserve branch.
    t=np.linspace(-1,1,1001)
    theta=np.arange(len(t))*math.pi*(math.sqrt(5.)-1.)
    r=np.sqrt((1-t)*(1+t))
    grid=np.stack([r*np.cos(theta),r*np.sin(theta),t],axis=1)
    for name in sorted(data):
        for part in data[name]['parts']:
            s,c=sim.local(part,grid,True)
            h,p=sim.local(part,grid,False)
            check(not np.any((s!=h)&(c*p>1e-14)),'diagonal signs')
            for first in (True,False):
                a,w=sim.local(part,grid,first)
                b,v=sim.local(part,-grid,first)
                check(np.max(abs(w-v))<2e-10,'parity')
                check(not np.any((a==b)&(w*v>1e-10)&(abs(t)>1e-12)),'antipodal spins')
        print('Checked',len(data[name]['parts']),'branches of',name,'on a 1001-point spiral.')
    plans=['example','three','three-equal','one','equal',
           ('0.8','0.74'),('0.74','0.8'),('1','0.6'),('0.3','0.55')]
    for option in plans:
        law=sim.plan(data,option) if isinstance(option,str) else sim.plan(data,None,option)
        a,b,rows=law
        check(abs(sum(w for w,_,_ in rows)-1.)<2e-12,'normalization')
        for u in (-1.,-.51,0.,.5,1.):
            y=np.array([math.sqrt(1-u*u),0.,u])
            table=sim.sample(rng,law,x,y,trials)
            theory=sim.target(a,b,u)
            total+=int(table.sum())
            check(np.all(table[theory==0]==0),'impossible outcome')
            delta=abs(table/trials-theory)
            worst=max(worst,float(delta.max()))
            # A loose smoke test only, never used to prove an endpoint.
            check(np.max(delta)<.025,'frequency deviation')
        print('Passed five angles at efficiencies %.12f, %.12f'%(a,b))
    for pair in [('.8','.8'),('.79','.79')]:
        try:sim.plan(data,None,pair)
        except ValueError:pass
        else:raise ArithmeticError('should not sample outside certificate')
    print('All',total,'trials counted. Maximum cell-frequency difference %.6g.'%worst)
    print('NUMERICAL SAMPLER REGRESSIONS PASSED')

if __name__=='__main__':main()
