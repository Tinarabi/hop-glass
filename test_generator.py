import json
from pathlib import Path
import unittest
import numpy as np
from generator import transient, propagate
from followup import count_tail, simulate, endpoint, curves


class Generator(unittest.TestCase):
    def test_injection_and_wrap(self):
        q, loss, p = transient(np.zeros((3,4)),field=0)
        np.testing.assert_array_equal(q[0],[-3,1,0,1,1,0,0,0])
        np.testing.assert_array_equal(loss,[0]*4+[1]*4)
        np.testing.assert_array_equal(p,[.25]*4+[0]*4)
        np.testing.assert_allclose(q.sum(axis=1)+loss,0,atol=1e-12)

    def test_two_transient_planes(self):
        # For unit longitudinal rates the two decay rates solve r²−3r+1=0.
        s, area = propagate(*transient(np.zeros((3,5)),field=0),100)
        t = np.arange(101)*5
        a, b = (3-np.sqrt(5))/2, (3+np.sqrt(5))/2
        expected = (b*np.exp(-a*t)-a*np.exp(-b*t))/(b-a)
        rmst = (b*(-np.expm1(-a*t))/a-a*(-np.expm1(-b*t))/b)/(b-a)
        np.testing.assert_allclose(s,expected,rtol=0,atol=1e-10)
        np.testing.assert_allclose(area,rmst,rtol=0,atol=1e-8)

    def test_missing_collector_and_invalid_rates(self):
        q, loss, p = transient(np.zeros((3,5)))
        q[np.diag_indices(len(q))] += loss
        with self.assertRaises(ValueError):
            propagate(q,loss,p,2)
        with self.assertRaises(ValueError):
            transient(np.zeros((3,2)))
        with self.assertRaises(FloatingPointError):
            transient([[0,0,0],[100,100,100]])

    def test_count_tail(self):
        self.assertAlmostEqual(count_tail([.2,.7],1,2),.28)
        self.assertEqual(count_tail([0.,1.],10,10),1.)
        self.assertEqual(count_tail([0.,1.],10,11),0.)

    def test_horizon(self):
        exact = np.full((2,101),.5)
        arrivals = np.array([[250,251],[500,np.inf]])
        c = curves(exact,arrivals)
        stats = endpoint(10,'fixture',250,exact,np.zeros_like(exact),arrivals,c)
        self.assertEqual(stats['n_censored'],3)
        self.assertIsNone(stats['median_ns'])
        self.assertEqual(stats['rmst_sample_ns'],250.)
        self.assertEqual(c['sample'][-1],.25)
        self.assertAlmostEqual(c['conditional_se'][-1],.25)

    def test_thickness(self):
        a,b = [simulate(l,16) for l in (10,16)]
        self.assertTrue(np.all(np.array(a[2])<=np.array(b[2])))
        self.assertTrue(np.all(a[0]<=b[0]+1e-10))

    def test_report_and_replay(self):
        folder = Path(__file__).parent/'survival'
        raw = (folder/'curves.json').read_text()
        self.assertIn(raw,(folder/'index.html').read_text())
        data = json.loads(raw)
        self.assertTrue(all(data['checks'].values()))
        for row in data['summary']:
            if row['maps']=='original16' and row['length_nm']==10 and row['horizon_ns']==500:
                # Archived end point and separate dense matrix-exponential audit.
                self.assertEqual(row['n_censored'],138)
                self.assertAlmostEqual(row['exact'],.3504650571010771,delta=1e-10)
        self.assertTrue(data['paths'][0]['collected'])
        self.assertIsNone(data['paths'][1]['steps'][-1]['to'])
