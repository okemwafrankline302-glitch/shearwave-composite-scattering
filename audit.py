"""Check stored field geometry, snapshots, reference traces and derived metrics."""
import sys
from pathlib import Path
import numpy as np
from shearwave.model import medium,Grid,metrics,pulse,centers
from shearwave.statistics import read,subset,mode_weights,paired_difference

def audit(out):
    sizes=dict(runs=96,energy=5088,centers=768,modes=1040,effects=21,windows=12,refine=12,replication=48,repeat_summary=3)
    data={k:read(out,k) for k in sizes}
    for key,total in sizes.items():
        np.testing.assert_equal(len(data[key]),total)
        for col in data[key].dtype.names:
            if data[key][col].dtype.kind=='f':
                np.testing.assert_equal(np.isfinite(data[key][col]).all(),True)
    r=data['runs']
    np.testing.assert_equal(r['cells'],np.full(len(r),1920))
    np.testing.assert_array_less(np.abs(data['energy']['drift']),1e-10)
    np.testing.assert_array_less(data['refine']['max_drift'],1e-10)
    np.testing.assert_allclose(r['left']+r['slab']+r['right'],1,atol=1e-10)
    np.testing.assert_allclose(r['share'],r['coherent']/r['total'])
    for row in data['effects']:
        samples=[subset(r,wave=row['wave'],layout=k) for k in ('aligned','shifted')]
        for sample in samples:
            np.testing.assert_array_equal(sample['seed'],np.arange(100,116))
        expected=paired_difference(*[s[row['metric']] for s in samples])
        np.testing.assert_allclose(expected,[row[k] for k in ['difference','lower','upper','positive']],atol=1e-11)
    for seed in range(100,116):
        for layout in ('aligned','shifted'):
            c=subset(data['centers'],seed=seed,layout=layout)
            np.testing.assert_array_equal(np.c_[c['x'],c['y']],centers(seed,layout))
    for wave in [16,24,36]:
        with np.load(out/'fields'/f'clean_{wave}.npz') as f:
            np.testing.assert_equal(f['trace'].shape,(521,128))
            np.testing.assert_allclose(f['trace'].std(axis=1),0,atol=1e-12)
    with np.load(out/'fields'/'clean_24.npz') as f:
        ref=f['trace']
    for seed in range(100,108):
        for layout in ('aligned','shifted'):
            with np.load(out/'fields'/f'{layout}_{seed}.npz') as f:
                u,mu,trace=f['u'],f['mu'],f['trace']
                np.testing.assert_equal(u.shape,(53,128,256))
                np.testing.assert_equal(np.isfinite(u).all(),True)
                np.testing.assert_array_equal(f['time'],np.arange(0,261,5))
                np.testing.assert_array_equal(mu,medium(Grid(),seed,layout)[:,96:352])
                np.testing.assert_allclose(u[0],pulse(Grid(),0,24)[:,96:352],atol=1e-7)
                np.testing.assert_allclose(.5*(u[:,:,167]+u[:,:,168]),trace[::10],atol=2e-7)
                row=subset(r,seed=seed,layout=layout,wave=24)[0]
                np.testing.assert_allclose(metrics(trace,ref,.5),[row[k] for k in ['total','coherent','share','centroid']])
                weights=subset(data['modes'],seed=seed,layout=layout)['fraction']
                np.testing.assert_allclose(weights,mode_weights(trace),atol=1e-13)
                np.testing.assert_allclose(weights[0],row['share'])
    repeat=data['replication']
    np.testing.assert_array_equal(repeat['seed'],np.repeat(np.arange(600,624),2))
    np.testing.assert_array_equal(repeat['stop'],np.tile([200,260],24))
    np.testing.assert_allclose(repeat['shifted']-repeat['aligned'],repeat['difference'])
    d=repeat['difference'].reshape(-1,2)
    for row,values in zip(data['repeat_summary'],[d[:,0],d[:,1],d[:,1]-d[:,0]]):
        np.testing.assert_allclose(paired_difference(np.zeros(len(values)),values),
                                   [row[k] for k in ['difference','lower','upper','positive']])
    print('Verified 16 field histories, 3 controls and',sum(sizes.values()),'records.')
if __name__=='__main__':
    audit(Path(sys.argv[1] if len(sys.argv)>1 else 'results'))
