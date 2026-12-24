"""Inspect paired wavefields or solve a new two-geometry experiment."""
import argparse
from pathlib import Path
import numpy as np
from .model import Grid,medium,propagate,metrics

def inspect(root,seed,time,output):
    import matplotlib.pyplot as plt
    if time%5 or not 0<=time<=260:
        raise ValueError('Use times 0, 5, ..., 260')
    fig,axes=plt.subplots(2,1,figsize=(10,8),layout='constrained')
    for ax,k in zip(axes,['aligned','shifted']):
        with np.load(root/'fields'/f'{k}_{seed}.npz') as f:
            im=ax.imshow(f['u'][time//5],origin='lower',extent=(96,352,0,128),
                         cmap='RdBu_r',vmin=-1,vmax=1,interpolation='none')
            ax.contour(np.arange(96,352)+.5,np.arange(128)+.5,f['mu'],levels=[.625],colors='#23384d',linewidths=.6)
            ax.axvline(264,color='#115e59',ls='--')
            ax.set_title(f'{k.title()}    •    seed {seed}    •    t = {time}')
            ax.set(xlabel='x',ylabel='y')
    fig.colorbar(im,ax=axes,label='Out-of-plane displacement',shrink=.70)
    if output:
        fig.savefig(output,dpi=180)
    else:
        plt.show()
    plt.close(fig)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    sub=p.add_subparsers(dest='action',required=True)
    show=sub.add_parser('view',help='Plot archived snapshots')
    show.add_argument('--seed',type=int,default=104,choices=range(100,108))
    show.add_argument('--time',type=int,default=155)
    show.add_argument('--output',type=Path)
    show.add_argument('--root',type=Path,default=Path('results'))
    calc=sub.add_parser('solve',help='Run fresh paired simulations')
    calc.add_argument('--seed',type=int,default=300)
    calc.add_argument('--wave',type=float,default=24.)
    calc.add_argument('--soft',type=float,default=.25)
    calc.add_argument('--radius',type=float,default=5.)
    args=p.parse_args()
    if args.action=='view':
        inspect(args.root,args.seed,args.time,args.output)
        return
    grid=Grid()
    _,ref,_=propagate(grid,medium(grid,0,'clean'),args.wave)
    print('layout, total, coherent, share, centroid, right energy')
    for layout in ('aligned','shifted'):
        mu=medium(grid,args.seed,layout,args.soft,args.radius)
        log,trace,_=propagate(grid,mu,args.wave)
        print(layout,*metrics(trace,ref,grid.dt),log[-1,3],sep=', ')
if __name__=='__main__':
    main()
