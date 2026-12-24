"""Pair-preserving contrasts and transverse receiver spectra."""
import numpy as np

def paired_difference(a,b,draws=5000):
    """Return shifted minus aligned mean, percentile interval and win count."""
    a,b=np.asarray(a),np.asarray(b)
    if a.shape!=b.shape or a.ndim!=1 or len(a)<2 or not np.isfinite(a+b).all():
        raise ValueError('Expect two finite matched vectors')
    d=b-a
    rng=np.random.default_rng(912)
    means=rng.choice(d,(draws,len(d))).mean(1)
    return d.mean(),*np.quantile(means,[.025,.975]),int(np.sum(d>0))

def mode_weights(trace):
    """Fraction of squared receiver velocity by absolute transverse mode."""
    v=np.diff(trace,axis=0)
    power=np.sum(abs(np.fft.rfft(v,axis=1))**2,axis=0)
    power[1:]*=2
    if v.shape[1]%2==0:
        power[-1]/=2
    if not power.sum()>0:
        raise ValueError('Receiver is silent')
    return power/power.sum()

def read(out,name):
    return np.genfromtxt(out/(name+'.csv'),delimiter=',',names=True,dtype=None,encoding='utf8')

def subset(a,**kw):
    for k,v in kw.items():
        a=a[a[k]==v]
    return a
