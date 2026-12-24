import unittest
import numpy as np
from shearwave.model import Grid,Strip,medium,centers,pulse,propagate,harmonic,metrics
from shearwave.statistics import paired_difference,mode_weights

class WaveTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.grid=Grid()
        cls.m=medium(cls.grid,109,'shifted')
        cls.op=Strip(cls.grid,cls.m)
        rng=np.random.default_rng(71)
        cls.u=rng.normal(size=cls.m.shape)
        cls.v=rng.normal(size=cls.m.shape)

    def test_rigid_body(self):
        np.testing.assert_allclose(self.op.force(np.ones_like(self.u)),0)

    def test_mean_force(self):
        self.assertLess(abs(self.op.force(self.u).sum()),1e-9)

    def test_reciprocity(self):
        self.assertAlmostEqual(np.sum(self.op.force(self.u)*self.v),np.sum(self.op.force(self.v)*self.u),places=9)

    def test_energy(self):
        w=self.op.step(self.u,self.v)
        first=self.op.energy(self.u,self.v)
        self.assertGreater(first,0)
        self.assertAlmostEqual(self.op.energy(self.v,w)/first,1,places=13)

    def test_partition(self):
        self.assertAlmostEqual(self.op.partition(self.u,self.v).sum()/self.op.energy(self.u,self.v),1,places=13)

    def test_time_reversal(self):
        w=self.op.step(self.u,self.v)
        np.testing.assert_allclose(self.u,self.op.step(w,self.v),atol=1e-14)

    def test_periodicity(self):
        shifted=Strip(self.grid,np.roll(self.m,7,0))
        np.testing.assert_allclose(shifted.force(np.roll(self.u,7,0)),np.roll(self.op.force(self.u),7,0))

    def test_uniform_mode(self):
        op=Strip(self.grid,np.ones_like(self.m))
        q=2*np.pi*7/128
        u=np.cos(q*np.arange(128))[:,None]*np.ones_like(self.m)
        np.testing.assert_allclose(op.force(u),-4*np.sin(q/2)**2*u,atol=1e-13)

    def test_discrete_dispersion(self):
        q=2*np.pi*4/128
        op=Strip(self.grid,np.ones_like(self.m))
        u=np.cos(q*np.arange(128))[:,None]*np.ones_like(self.m)
        angle=2*np.arcsin(self.grid.courant*np.sin(q/2))
        np.testing.assert_allclose(op.step(u*np.cos(angle),u),u*np.cos(angle),atol=1e-13)

    def test_clean_front(self):
        log,tr,_=propagate(self.grid,np.ones_like(self.m),24,stop=200)
        self.assertLess(np.std(tr,axis=1).max(),1e-13)
        self.assertLess(abs(np.argmax(abs(tr[:,0]))*.5-184),4)
        self.assertLess(abs(log[:,4]).max(),1e-10)

    def test_harmonic(self):
        self.assertAlmostEqual(harmonic(1,.25),.4)

    def test_matched(self):
        for seed in (100,102,105):
            a,b=[medium(self.grid,seed,l) for l in ('aligned','shifted')]
            np.testing.assert_allclose(a.sum(0),b.sum(0))
            self.assertEqual(np.sum(a<1),1920)

    def test_clean_receiver(self):
        a=np.repeat(np.arange(12.)[:,None],32,1)
        np.testing.assert_allclose(metrics(a,a,1),[1,1,1,5.5])

    def test_transverse_mode(self):
        for n in [31,32]:
            q=np.cos(2*np.pi*3*np.arange(n)/n)
            w=mode_weights(np.outer(np.arange(9),q))
            self.assertAlmostEqual(w[3],1)

    def test_nyquist(self):
        a=np.outer(np.arange(12),(-1.)**np.arange(32))
        self.assertAlmostEqual(mode_weights(a)[-1],1)

    def test_parseval(self):
        w=mode_weights(self.u)
        self.assertAlmostEqual(w[0],metrics(self.u,self.u,.5)[2])

    def test_bootstrap(self):
        a=np.arange(10.)
        np.testing.assert_allclose(paired_difference(a,a+2),[2,2,2,10])

    def test_guards(self):
        with self.assertRaises(ValueError): Grid(1,.8)
        with self.assertRaises(ValueError): medium(self.grid,1,'aligned',soft=0)
        with self.assertRaises(ValueError): pulse(self.grid,0,4)
        with self.assertRaises(ValueError): centers(1,'missing')
        with self.assertRaises(ValueError): mode_weights(np.zeros((3,3)))
