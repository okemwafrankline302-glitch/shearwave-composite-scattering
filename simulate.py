"""Generate paired wavefields, traces and validation tables."""
from pathlib import Path
import csv,sys
import numpy as np
from shearwave.model import Grid,medium,propagate,metrics,centers

def table(out,name,names,rows):
    with (out/(name+'.csv')).open('w',newline='') as f:
        w=csv.writer(f)
        w.writerow(names.split())
        w.writerows(rows)

def run(out):
    folder=out/'fields'
    folder.mkdir(parents=True,exist_ok=True)
    m,energy,coords=[],[],[]
    grid=Grid()
    for wave in (16,24,36):
        _,ref,_=propagate(grid,medium(grid,0,'clean'),wave)
        np.savez_compressed(folder/f'clean_{wave}.npz',trace=ref)
        for seed in range(100,116):
            for style in ['aligned','shifted']:
                full=wave==24 and seed<108
                mu=medium(grid,seed,style)
                log,tr,frames=propagate(grid,mu,wave,save=full)
                m.append((wave,seed,style,(mu<1).sum(),*metrics(tr,ref,grid.dt),*log[-1,1:4]))
                energy.extend((wave,seed,style,*r) for r in log)
                if wave==24:
                    coords.extend((seed,style,*xy) for xy in centers(seed,style))
                if full:
                    np.savez_compressed(folder/f'{style}_{seed}.npz',u=frames,mu=mu[:,96:352].astype('float32'),
                                        time=log[:,0],trace=tr,dt=grid.dt,x0=96.,h=1.)
            print(wave,seed,flush=True)
    table(out,'runs','wave seed layout cells total coherent share centroid left slab right',m)
    table(out,'energy','wave seed layout time left slab right drift',energy)
    table(out,'centers','seed layout x y',coords)

if __name__=='__main__':
    run(Path(sys.argv[1] if len(sys.argv)>1 else 'results'))
