"""Summarize paired sweeps and extract diffraction signatures."""
from pathlib import Path
import sys
import numpy as np
from simulate import table
from shearwave.statistics import read,subset,paired_difference,mode_weights

def run(out):
    r=read(out,'runs')
    rows=[]
    for wave in np.unique(r['wave']):
        a,b=[subset(r,wave=wave,layout=k) for k in ('aligned','shifted')]
        np.testing.assert_array_equal(a['seed'],b['seed'])
        for metric in ('total','coherent','share','centroid','left','slab','right'):
            x,y=a[metric],b[metric]
            rows.append((wave,metric,x.mean(),y.mean(),*paired_difference(x,y)))
    table(out,'effects','wave metric aligned shifted difference lower upper positive',rows)
    rows=[]
    for seed in range(100,108):
        for layout in ('aligned','shifted'):
            with np.load(out/'fields'/f'{layout}_{seed}.npz') as f:
                weights=mode_weights(f['trace'])
                rows.extend((seed,layout,i,w) for i,w in enumerate(weights))
    table(out,'modes','seed layout mode fraction',rows)
    rows=[]
    energy=read(out,'energy')
    for wave in (16,24,36):
        for at in (200,220,240,260):
            a,b=[subset(energy,wave=wave,layout=k,time=at) for k in ('aligned','shifted')]
            rows.append((wave,at,*paired_difference(a['right'],b['right'])))
    table(out,'windows','wave stop difference lower upper positive',rows)

if __name__=='__main__':
    run(Path(sys.argv[1] if len(sys.argv)>1 else 'results'))
