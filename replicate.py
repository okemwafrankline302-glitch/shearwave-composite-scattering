"""Fixed gates for a separate ensemble at carrier wavelength 36."""
from pathlib import Path
import sys
import numpy as np
from shearwave.model import Grid,medium,propagate
from shearwave.statistics import paired_difference
from simulate import table

def run(out):
    raw=[]
    grid=Grid()
    for seed in range(600,624):
        logs=[propagate(grid,medium(grid,seed,k),36)[0] for k in ('aligned','shifted')]
        for t in (200,260):
            a,b=[d[t//5,3] for d in logs]
            raw.append((seed,t,a,b,b-a))
    table(out,'replication','seed stop aligned shifted difference',raw)
    r=np.array(raw)
    dif=r[:,4].reshape(-1,2)
    rows=[]
    for i,time in enumerate(('early','late','late_minus_early')):
        delta=dif[:,i] if i<2 else dif[:,1]-dif[:,0]
        rows.append((time,*paired_difference(np.zeros(len(delta)),delta)))
    table(out,'repeat_summary','contrast difference lower upper positive',rows)

if __name__=='__main__':
    run(Path(sys.argv[1] if len(sys.argv)>1 else 'results'))
