import unittest
from random import Random
import numpy as np
from hops import graph, event, rate, track, quantile, KB, MOVES


class Walk(unittest.TestCase):
    def test_balance(self):
        e=np.random.default_rng(42).normal(0,.04,(5,7))
        g=graph(e,300,0,closed=True)
        for i,edges in g.items():
            for j,w in edges.items():
                self.assertAlmostEqual(w/g[j][i]/np.exp((e[i]-e[j])/(KB*300)),1,delta=1e-10)
        self.assertIn((0,6),g[(0,0)])
        self.assertNotIn((4,0),g[(0,0)])

    def test_msd(self):
        # Unwrapped square grid at t=5 ns, w=1/ns per link.
        rng=Random(702)
        radii=[]
        rates=dict.fromkeys(MOVES,1.)
        for _ in range(5000):
            x=y=t=0
            while True:
                dt,(dx,dy)=event(rates,rng)
                t+=dt
                if t>5:
                    break
                x+=dx
                y+=dy
            radii.append(x*x+y*y)
        self.assertLess(abs(np.mean(radii)-20),5*np.std(radii,ddof=1)/np.sqrt(len(radii)))

    def test_clock(self):
        samples=np.array([event({0:1.,1:3.},self.rng) for _ in range(20000)])
        for p,estimate in ((.75,samples[:,1].mean()),(np.exp(-1),(samples[:,0]>.25).mean())):
            self.assertLess(abs(estimate-p),5*np.sqrt(p*(1-p)/len(samples)))

    def setUp(self):
        self.rng=Random(357)

    def test_reversal(self):
        for sign in (-1,1):
            weights={x:rate(-sign*x*.02,300) for x in (-1,1)}
            steps=[event(weights,self.rng)[1] for _ in range(2000)]
            self.assertGreater(sign*np.mean(steps),0)

    def test_censoring(self):
        self.assertIsNone(quantile([1,2,np.inf,np.inf],.9))
        self.assertEqual(quantile([1,2,np.inf,np.inf],.5),2)
        g=graph(np.zeros((3,4)),300,0)
        self.assertEqual(g[(2,1)],{})
        self.assertEqual(track(g,4,1e-10,15)[-1][1],1e-10)
        self.assertEqual(track(g,4,10,15),track(g,4,10,15))

    def test_bad(self):
        self.assertEqual(event({'a':0},self.rng),(np.inf,None))
        for w in (-1,np.nan,np.inf):
            with self.assertRaises(ValueError):
                event({'a':w},self.rng)
        with self.assertRaises(ValueError):
            rate(1,0)
        with self.assertRaises(FloatingPointError):
            rate(100,300)
        with self.assertRaises(ValueError):
            graph(np.zeros((8,2)),300,0)

    def test_device_field(self):
        pos=graph(np.zeros((5,5)),300,.02)
        neg=graph(np.zeros((5,5)),300,-.02)
        self.assertEqual(pos[1,0][2,0],neg[1,0][0,0])
        self.assertGreater(pos[1,0][2,0],pos[1,0][0,0])
        self.assertEqual(pos[1,0][1,4],1.)

    def test_outputs(self):
        from tempfile import TemporaryDirectory
        from pathlib import Path
        from study import cohort
        with TemporaryDirectory() as d:
            rows,stats,series=[],[],[]
            cohort(Path(d),(10,300,70),4,8,250,rows,stats,series)
            self.assertEqual(len(rows),32)
            self.assertAlmostEqual(series[-1][-3],sum(not r[6] for r in rows)/32)
            self.assertEqual(stats[-1][7],series[-1][-3])
