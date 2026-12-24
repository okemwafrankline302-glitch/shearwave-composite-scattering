"""Anti-plane shear waves in a periodic strip with traction-free ends."""
from dataclasses import dataclass
import numpy as np

@dataclass(frozen=True)
class Grid:
    scale:int=1
    courant:float=.5
    def __post_init__(self):
        if self.scale not in (1,2,3) or not 0<self.courant<1/np.sqrt(2):
            raise ValueError('Check scale and Courant number')
    @property
    def shape(self):
        return 128*self.scale,384*self.scale
    @property
    def h(self):
        return 1/self.scale
    @property
    def dt(self):
        return self.courant*self.h

def centers(seed,layout):
    """Use the same four centers in each column up to cyclic translation."""
    rng=np.random.default_rng(seed)
    base=np.sort(rng.choice(8,4,replace=False))*16+8
    if layout=='aligned':
        shifts=np.zeros(6,int)
    elif layout=='shifted':
        shifts=np.r_[0,rng.integers(0,128,5)]
    elif layout=='clean':
        return np.empty((0,2),dtype=int)
    else:
        raise ValueError('Unknown layout')
    return np.array([(144+16*i,(y+d)%128) for i,d in enumerate(shifts) for y in base])

def medium(grid,seed,layout,soft=.25,radius=5.):
    if not 0<soft<=1 or not 0<radius<8:
        raise ValueError('Require positive soft modulus <= 1 and separated disks')
    ny,nx=grid.shape
    y,x=(np.arange(ny)+.5)*grid.h,(np.arange(nx)+.5)*grid.h
    mu=np.ones(grid.shape)
    for cx,cy in centers(seed,layout):
        cols=np.abs(x-cx)<radius
        dy=(y-cy+64)%128-64
        mask=dy[:,None]**2+(x[cols]-cx)**2<radius**2
        mu[:,cols]=np.where(mask,soft,mu[:,cols])
    return mu

def pulse(grid,time,wavelength):
    if not np.isfinite(wavelength) or wavelength<6*grid.h:
        raise ValueError('Use at least six sites per carrier wavelength')
    r=(np.arange(grid.shape[1])+.5)*grid.h-80-time
    return np.broadcast_to(np.exp(-.5*(r/16)**2)*np.cos(2*np.pi*r/wavelength),grid.shape).copy()

def harmonic(a,b):
    return 2*a*b/(a+b)

class Strip:
    def __init__(self,grid,mu):
        if mu.shape!=grid.shape or not np.all(np.isfinite(mu)&(mu>0)&(mu<=1)):
            raise ValueError('Incompatible grid or material')
        self.grid=grid
        self.x=harmonic(mu[:,:-1],mu[:,1:])
        self.y=harmonic(mu,np.roll(mu,-1,axis=0))
        self.is_flat=np.all(mu==1)

    def force(self,u):
        """Integrated force; absent longitudinal faces carry zero flux."""
        fx=np.diff(u,axis=1)*self.x
        fy=(np.roll(u,-1,axis=0)-u)*self.y
        f=fy-np.roll(fy,1,axis=0)
        f[:,:-1]+=fx
        f[:,1:]-=fx
        return f

    def step(self,old,now):
        return 2*now-old+self.grid.courant**2*self.force(now)

    def energy(self,a,b):
        """Exact leapfrog half-step invariant using a cross-time gradient."""
        v=(b-a)/self.grid.courant
        return .5*((v*v).sum()-(a*self.force(b)).sum())

    def partition(self,a,b):
        """Split face energies equally at the two cuts x=130 and 246."""
        e=.5*(((b-a)/self.grid.courant)**2).sum(axis=0)
        ex=.5*(np.diff(a,axis=1)*np.diff(b,axis=1)*self.x).sum(axis=0)
        e[1:]+=.5*ex
        e[:-1]+=.5*ex
        e+=.5*((np.roll(a,-1,0)-a)*(np.roll(b,-1,0)-b)*self.y).sum(axis=0)
        return np.array([v.sum() for v in np.split(e,[130*self.grid.scale,246*self.grid.scale])])

def propagate(grid,mu,wavelength,stop=260,save=False):
    """Receiver traces, energy partition and optional region snapshots."""
    op=Strip(grid,mu)
    a,b=pulse(grid,-grid.dt,wavelength),pulse(grid,0,wavelength)
    initial=op.energy(a,b)
    steps=round(stop/grid.dt)
    stride=round(5/grid.dt)
    if not np.isclose(steps*grid.dt,stop) or not np.isclose(stride*grid.dt,5):
        raise ValueError('Choose dt dividing the stop time and output interval')
    gate=264*grid.scale
    frames,diagnostics=[],[]
    trace=np.empty((steps+1,grid.shape[0]))
    for step in range(steps+1):
        trace[step]=.5*(b[:,gate-1]+b[:,gate])
        if step%stride==0:
            e=op.partition(a,b)/initial
            diagnostics.append([step*grid.dt,*e,e.sum()-1])
            if save:
                frames.append(b[:,96*grid.scale:352*grid.scale].astype('float32'))
        if step!=steps:
            a,b=b,op.step(a,b)
    return np.array(diagnostics),trace,np.array(frames)

def metrics(trace,ref,dt):
    """Receiver intensity proxies. This is not a flux transmission coefficient."""
    if trace.shape!=ref.shape or dt<=0:
        raise ValueError('Trace mismatch')
    v=np.diff(trace,axis=0)/dt
    ref_v=np.diff(ref,axis=0)/dt
    total=np.sum(v**2)/v.shape[1]
    coherent=np.sum(v.mean(axis=1)**2)
    norm=np.sum(ref_v**2)/v.shape[1]
    if norm<=0 or total<=0:
        raise ValueError('Trace is silent')
    time=(np.arange(len(v))+.5)*dt
    power=(v*v).mean(1)
    return total/norm,coherent/norm,coherent/total,(power@time)/power.sum()
