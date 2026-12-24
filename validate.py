"""Refine dt and dx separately on two pairs. Run from project root."""
from pathlib import Path
import sys
import numpy as np
from shearwave.model import Grid,medium,propagate,metrics
from simulate import table

def run(out):
    out.mkdir(exist_ok=True,parents=True)
    rows=[]
    for scale,c in [(1,.5),(1,.25),(2,.5)]:
        grid=Grid(scale,c)
        _,ref,_=propagate(grid,medium(grid,0,'clean'),24)
        for seed in (100,101):
            for layout in ('aligned','shifted'):
                print(scale,c,seed,layout,flush=True)
                mu=medium(grid,seed,layout)
                log,tr,_=propagate(grid,mu,24)
                rows.append((scale,grid.dt,seed,layout,(mu<1).sum()*grid.h**2,*metrics(tr,ref,grid.dt),
                             *log[-1,1:4],np.max(abs(log[:,4]))))
    table(out,'refine','scale dt seed layout area total coherent share centroid left slab right max_drift',rows)
if __name__=='__main__':
    run(Path(sys.argv[1] if len(sys.argv)>1 else 'results'))
