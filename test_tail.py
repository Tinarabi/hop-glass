import csv
import hashlib
import json
import math
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest import mock
import numpy as np
import longrun
import reference
from hops import graph, track
from tail import (KT, Spectrum, arrival_quantile, contact_weights, draw_counts, envelope, mixture,
                  time_quantile, violations, weights)

HERE = Path(__file__).parent
TIMES = (500, 1000, 2000, 4000, 5000)


def table(name):
    with (HERE/name).open() as stream:
        return list(csv.DictReader(stream))


def barrier(climb):
    """One transient plane whose only useful exit costs `climb` after field work."""
    e = np.zeros((2, 8))
    e[1] = climb+.020
    return e


class Method(unittest.TestCase):
    def test_single_exponential(self):
        for climb in (0., .05):
            w = math.exp(-climb/(KT*300))
            s = Spectrum(barrier(climb))
            t = np.array([0., .5, 3., 40.])
            np.testing.assert_allclose(s.survival(t), np.exp(-w*t), rtol=0, atol=1e-12)
            np.testing.assert_allclose(s.absorbed(t), 1-np.exp(-w*t), rtol=0, atol=1e-12)
            np.testing.assert_allclose(s.restricted_mean(t), (1-np.exp(-w*t))/w, rtol=1e-11)
            self.assertAlmostEqual(time_quantile([s], .9)*w, math.log(10), delta=1e-9)
            other = reference.outgoing(barrier(climb))
            self.assertAlmostEqual(reference.injected(reference.survivors(other, 3.), 1), math.exp(-3*w), delta=1e-12)

    def test_walks_follow_single_exponential(self):
        w = math.exp(-.05/(KT*300))
        links = graph(barrier(.05), 300)
        ends = [track(links, 8, 1e5, 7000+i)[-1][1] for i in range(3000)]
        for p in (.5, .1):
            left = np.mean(np.array(ends) > -math.log(p)/w)
            self.assertLess(abs(left-p), 5*math.sqrt(p*(1-p)/3000))

    def test_mixture_before_quantile(self):
        w = math.exp(-.10/(KT*300))
        fast, slow = Spectrum(barrier(0.)), Spectrum(barrier(.10))
        both = time_quantile([fast, slow], .9)
        # The fast map is empty long before, so 0.5 exp(-w t) = 0.1.
        self.assertAlmostEqual(both, math.log(5)/w, delta=1e-6)
        self.assertGreater(abs(both-math.log(10)*(1+1/w)/2), 1.)
        heavy = time_quantile([fast, slow], .9, [1, 9])
        self.assertAlmostEqual(heavy, math.log(9)/w, delta=1e-6)
        self.assertAlmostEqual(time_quantile([fast, slow], .9, [1, 0]), math.log(10), delta=1e-9)
        self.assertAlmostEqual(float(mixture([fast, slow], 3., [1, 3])),
                               .25*math.exp(-3)+.75*math.exp(-3*w), delta=1e-12)
        for bad in ([1], [-1, 2], [0, 0], [math.nan, 1]):
            with self.assertRaises(ValueError):
                time_quantile([fast, slow], .9, bad)
        with self.assertRaises(ValueError):
            time_quantile([fast], 1.)

    def test_wrong_physics_is_visible(self):
        e = np.random.default_rng(2407).normal(0, .07, (11, 8))
        right = Spectrum(e)
        self.assertGreater(time_quantile([Spectrum(e, field=-.020)], .9), 50*time_quantile([right], .9))
        self.assertTrue(np.all(Spectrum(e, collector=.5).survival(TIMES) > right.survival(TIMES)))
        with self.assertRaises(ArithmeticError):
            time_quantile([Spectrum(e, collector=0.)], .9)
        q = reference.outgoing(e, field=-.020)
        self.assertAlmostEqual(reference.injected(reference.survivors(q, 500), 10),
                               float(Spectrum(e, field=-.020).survival(500)), delta=1e-9)

    def test_bounds_and_archive(self):
        t = np.r_[0., np.geomspace(.01, 1e5, 400)]
        rows = table('survival/maps.csv')
        self.assertEqual(len(rows), 256)
        for r in rows:
            n = int(r['length_nm'])
            e = np.random.default_rng(int(r['map_seed'])).normal(0, .07, (n+1, 8))
            s, stop = Spectrum(e), float(r['horizon_ns'])
            self.assertLess(abs(s.survival(stop)-float(r['exact'])), 1e-9)
            self.assertLess(abs(s.restricted_mean(stop)-float(r['rmst_exact_ns'])), 1e-6)
            if stop == 500:
                y = s.survival(t)
                self.assertLess(np.max(abs(y+s.absorbed(t)-1)), 1e-9)
                self.assertGreaterEqual(y.min(), 0)
                self.assertLess(np.max(np.diff(y)), 1e-10)

    def test_envelope(self):
        p = np.array([[.9, .5, .1], [.3, .2, .05]]).repeat(8, axis=0)
        rng = np.random.default_rng(3)
        band = envelope(p, 32, .01, 40000, rng)
        np.testing.assert_allclose(band['centre'], [.6, .35, .075])
        self.assertGreater(band['critical'], 2.6)       # wider than one checkpoint alone
        self.assertLess(band['critical'], 3.2)
        miss = violations(draw_counts(p, 32, 20000, rng)/512, band).any(axis=1).mean()
        self.assertGreater(miss, .004)
        self.assertLess(miss, .016)
        self.assertGreater(violations(draw_counts(p*.8, 32, 500, rng)/512, band).any(axis=1).mean(), .95)
        np.testing.assert_array_equal(violations([band['low'][0]-.01, .35, band['high'][2]+.01], band), [1, 0, 1])
        sure = envelope(np.ones((2, 2)), 5, .01, 50, rng)
        np.testing.assert_array_equal(violations([1., .9], sure), [0, 1])
        with self.assertRaises(ValueError):
            envelope([[.2, .3]], 4, .01, 10, rng)

    def test_quantile_only_after_crossing(self):
        self.assertEqual(arrival_quantile([1, 2, 3, 4, 5, 6, 7, 8, 9, np.inf], .9, 100), 9)
        self.assertIsNone(arrival_quantile([1, 2, 3, 4, 5, 6, 7, 8, np.inf, np.inf], .9, 100))
        self.assertIsNone(arrival_quantile([1, 2, 3, 4, 5, 6, 7, 8, 101, 102], .9, 100))
        self.assertEqual(longrun.limited(np.r_[np.arange(1., 99.), np.inf, np.inf, np.inf])[1], None)

    def test_no_walk_can_vanish(self):
        with TemporaryDirectory() as d, mock.patch.dict(longrun.ARMS, {'toy 10': (2400, 240000, 1, 6, 10)}):
            whole = longrun.follow(('toy 10', 0, d))
            file = next(Path(d).glob('*.json'))
            short = json.loads(file.read_text())
            short['walks'].pop(2)
            file.write_text(json.dumps(short))
            with self.assertRaises(ArithmeticError):
                longrun.collect('toy 10', [short])
            self.assertEqual(longrun.follow(('toy 10', 0, d)), whole)
            self.assertEqual(longrun.collect('toy 10', [whole])[1].shape, (1, 6))
            for key, value in (('end_ns', 4000.), ('x500', 10)):
                bad = json.loads(json.dumps(whole))
                w = next(w for w in bad['walks'] if not w['collected'])
                w[key] = value
                with self.assertRaises(ArithmeticError):
                    longrun.collect('toy 10', [bad])


class Saved(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.walks = table('tail/walks.csv')
        cls.checks = table('tail/checkpoints.csv')
        cls.quantiles = table('tail/quantiles.csv')
        cls.ends = {}
        for arm, (_, _, m, n, _) in longrun.ARMS.items():
            x = [float(w['end_ns']) if w['collected'] == '1' else np.inf for w in cls.walks if w['arm'] == arm]
            cls.ends[arm] = np.array(x).reshape(m, n)
        cls.maps = {a: [Spectrum(longrun.energies(a, i)) for i in range(longrun.ARMS[a][2])] for a in longrun.ARMS}

    def test_design(self):
        self.assertEqual((longrun.HORIZON, longrun.CHECKPOINTS, longrun.LEVEL, longrun.DRAWS), (5000, TIMES, .01, 200000))
        self.assertEqual(longrun.ARMS, {
            'development 10': (2400, 240000, 64, 24, 10), 'development 16': (2400, 240000, 64, 24, 16),
            'coupled 10': (410000, 41000000, 128, 32, 10), 'coupled 16': (410000, 41000000, 128, 32, 16),
            'separate 10': (420000, 42000000, 128, 32, 10), 'separate 16': (430000, 43000000, 128, 32, 16)})
        self.assertEqual(len(self.walks), 2*1536+4*4096)

    def test_walks_from_seeds(self):
        for arm, (first, walk0, _, n, length) in longrun.ARMS.items():
            rows = [w for w in self.walks if w['arm'] == arm]
            for i in (1, 5):
                g = graph(longrun.energies(arm, i), 300)
                for k in (0, n-1):
                    w = rows[i*n+k]
                    self.assertEqual((int(w['map_seed']), int(w['walk_seed'])), (first+i, walk0+1000*i+k))
                    path = track(g, 8, 5000., walk0+1000*i+k)
                    self.assertEqual(float(w['end_ns']), path[-1][1])
                    self.assertEqual(int(w['collected']), int(path[-1][3] is not None))

    def test_first_study_is_a_prefix(self):
        for r in table('survival/maps.csv'):
            row = self.ends[f"development {r['length_nm']}"][int(r['map_seed'])-2400]
            self.assertEqual((row > float(r['horizon_ns'])).sum(), int(r['censored']))

    def test_shared_walk_order(self):
        for kind in ('development', 'coupled'):
            short = [w for w in self.walks if w['arm'] == kind+' 10']
            long = [w for w in self.walks if w['arm'] == kind+' 16']
            for a, b in zip(short, long):
                self.assertEqual(a['walk_seed'], b['walk_seed'])
                # The thin film ends where the same walk first meets plane 10 of the thick one.
                self.assertEqual(a['end_ns'] if a['collected'] == '1' else '', b['plane10_ns'])
            self.assertTrue(np.all(self.ends[kind+' 16'] >= self.ends[kind+' 10']))

    def test_checkpoints(self):
        self.assertEqual(len(self.checks), 30)
        for r in self.checks:
            arm, t = r['arm'], int(r['checkpoint_ns'])
            ends, n = self.ends[arm], self.ends[arm].size
            self.assertEqual(int(r['at_risk']), (ends > t).sum())
            self.assertEqual(int(r['at_risk'])+int(r['collected']), n)
            p = np.array([s.survival(t) for s in self.maps[arm]])
            self.assertAlmostEqual(float(r['observed']), (ends > t).mean(), delta=1e-12)
            self.assertAlmostEqual(float(r['model']), p.mean(), delta=1e-10)
            sd = math.sqrt((p*(1-p)).sum()*ends.shape[1])/n
            c = float(r['critical'])
            self.assertTrue(3.35 < c < 3.6 if arm in longrun.FRESH else 2.95 < c < 3.15)
            self.assertAlmostEqual(float(r['low']), p.mean()-c*sd, delta=1e-10)
            self.assertAlmostEqual(float(r['high']), p.mean()+c*sd, delta=1e-10)
            self.assertEqual(int(r['outside']), int(abs((ends > t).mean()-p.mean()) > c*sd))
            self.assertAlmostEqual(float(r['rmst_observed_ns']), np.minimum(ends, t).mean(), delta=1e-8)
            self.assertAlmostEqual(float(r['rmst_model_ns']), np.mean([s.restricted_mean(t) for s in self.maps[arm]]), delta=1e-6)

    def test_quantiles(self):
        self.assertEqual(len(self.quantiles), 24)
        for r in self.quantiles:
            arm, level = r['arm'], float(r['level'])
            field = [longrun.energies(arm, i) for i in range(len(self.maps[arm]))]
            w = contact_weights(field) if r['map_weights'] == 'contact' else weights(np.ones(len(field)))
            t = float(r['model_ns'])
            self.assertLess(abs(mixture(self.maps[arm], t, w)-(1-level)), 1e-6)
            own = np.array([time_quantile([s], level) for s in self.maps[arm]])
            self.assertAlmostEqual(float(r['mean_of_map_quantiles_ns'])/(w @ own), 1, delta=1e-9)
            if r['map_weights'] == 'equal':
                seen = arrival_quantile(self.ends[arm].ravel(), level, 5000)
                self.assertEqual(r['observed_ns'], '' if seen is None else str(seen))
                self.assertTrue(float(r['model_map_low_ns']) < t < float(r['model_map_high_ns']))
            else:
                self.assertEqual(r['observed_status'], 'not sampled')

    def test_contrasts_and_transfer(self):
        q = {(r['arm'], r['level']): float(r['model_ns']) for r in self.quantiles if r['map_weights'] == 'equal'}
        for r in table('tail/contrasts.csv'):
            self.assertLess(float(r['low']), float(r['model']))
            self.assertLess(float(r['model']), float(r['high']))
            if r['unit'] == 'pp':
                t = int(r['quantity'].split()[2])
                a, b = [np.mean([s.survival(t) for s in self.maps[r[x]]]) for x in ('short', 'long')]
                self.assertAlmostEqual(float(r['model']), 100*(b-a), delta=1e-8)
                self.assertEqual(r['walks_out_of_order'], '0' if r['design'] == 'paired' else '')
            else:
                level = {'p50': '0.5', 'p90': '0.9'}[r['quantity'][:3]]
                self.assertAlmostEqual(float(r['model']), q[r['long'], level]/q[r['short'], level], delta=1e-4)
        rows = table('tail/transfer.csv')
        self.assertEqual(len(rows), 8)
        for r in rows:
            old = q['development '+r['arm'].split()[1], r['level']]
            self.assertAlmostEqual(float(r['ratio']), q[r['arm'], r['level']]/old, delta=1e-4)
            self.assertEqual(int(r['one_inside']), int(float(r['low']) <= 1 <= float(r['high'])))

    def test_second_solver(self):
        for arm in longrun.ARMS:
            i, n = 3, longrun.ARMS[arm][4]
            q = reference.outgoing(longrun.energies(arm, i))
            for t in (500, 5000):
                self.assertLess(abs(reference.injected(reference.survivors(q, t), n)-self.maps[arm][i].survival(t)), 1e-9)
        saved = table('tail/reference.csv')
        self.assertEqual([r['quantity'] for r in saved], ['survival', 'restricted mean (ns)', 'archived survival',
                                                          'archived restricted mean (ns)', 'quantile residual'])
        for r in saved:
            self.assertEqual(r['passed'], str(int(float(r['largest_difference']) <= float(r['limit']))))

    def test_page(self):
        raw = (HERE/'tail/results.json').read_text().rstrip('\n')
        page = (HERE/'tail/index.html').read_text()
        self.assertEqual(page, (HERE/'tail.in').read_text().replace('/*DATA*/null', raw))
        data = json.loads(raw)
        for key, rows in (('checkpoints', self.checks), ('quantiles', self.quantiles), ('contrasts', table('tail/contrasts.csv'))):
            self.assertEqual([[('' if v is None else str(v)) for v in r.values()] for r in data[key]],
                             [list(r.values()) for r in rows])
        # What the visible status and the model line rely on.
        for text in ('reached=r.observed<=.1', "'90th percentile not reached'", 'stroke-dasharray="2 5"',
                     'Landscape ${r.map_seed}', "e=q('equal')"):
            self.assertIn(text, page)
        for r in data['replays']:
            w = next(w for w in self.walks if w['arm'] == r['arm'] and int(w['walk_seed']) == r['walk_seed'])
            self.assertEqual((float(w['end_ns']), int(w['collected']), int(w['map_seed'])),
                             (r['end_ns'], r['collected'], r['map_seed']))
            path = track(graph(longrun.energies(r['arm'], r['map_seed']-410000), 300), 8, 5000., r['walk_seed'])
            self.assertEqual(r['steps'], [[round(s[0], 3), *s[2]] for s in path])

    def test_heaviest_map(self):
        arm = 'separate 16'
        weights = contact_weights([longrun.energies(arm, i) for i in range(128)])
        top = int(np.argmax(weights))
        self.assertAlmostEqual(weights[top], .64, places=2)
        rest = np.delete(weights, top)
        value = time_quantile([m for i, m in enumerate(self.maps[arm]) if i != top], .9, rest/rest.sum())
        self.assertEqual(round(value), 5855)
        for name in ('NOTES.md', 'tail/index.html'):
            self.assertIn('64% of the weight', (HERE/name).read_text())

    def test_readme(self):
        text = ' '.join((HERE/'NOTES.md').read_text().replace('*', '').split())
        q = {(r['arm'], r['map_weights']): r for r in self.quantiles if r['level'] == '0.9'}
        for arm in longrun.FRESH:
            r = q[arm, 'equal']
            where = arm.replace('coupled', 'shared maps,').replace('separate', 'own maps,')
            line = (f"| {where} nm | {float(r['model_ns']):.0f} | {float(r['observed_ns']):.0f} "
                    f"| {float(r['mean_of_map_quantiles_ns']):.0f} | {float(q[arm, 'contact']['model_ns']):.0f} |")
            self.assertIn(line, text)
        gap = [100*(float(q[a, 'equal']['observed_ns'])/float(q[a, 'equal']['model_ns'])-1) for a in longrun.FRESH]
        self.assertIn(f'{min(gap):.1f}% to {max(gap):.1f}% later', text)
        ratio = [(float(r['low']), float(r['high'])) for r in table('tail/transfer.csv') if r['level'] == '0.9']
        self.assertIn(f'from {min(ratio)[0]:.2f} to {max(b for _, b in ratio):.2f}', text)
        self.assertTrue(all(a <= 1 <= b for a, b in ratio))
        for r in table('tail/contrasts.csv'):
            if r['quantity'] == 'p90 ratio' and not r['short'].startswith('dev'):
                self.assertIn(' '.join(f'{float(r[k]):.2f}' for k in ('model', 'low', 'high')),
                              text.replace(', with a 95% interval of', '').replace('(', '').replace(' to ', ' '))
        for arm in longrun.FRESH:       # "within path noise"
            r = q[arm, 'equal']
            self.assertTrue(float(r['walk_low_ns']) < float(r['model_ns']) < float(r['walk_high_ns']))
        flagged = sum(int(r['outside']) for r in self.checks if r['arm'] in longrun.FRESH)
        self.assertIn(f'{20-flagged} of 20 checkpoints', text)
        s = {(r['length_nm'], r['walks_follow']): 100*float(r['flagged']) for r in table('tail/sensitivity.csv')}
        low = [s[n, 'field 5% low'] for n in ('10', '16')]
        self.assertIn(f'{low[0]:.0f}% (10 nm) and {low[1]:.0f}% (16 nm) of repeats', text)

    def test_first_study_untouched(self):
        digest = hashlib.sha256()
        for name in sorted(['survival/comparison.png', 'survival/curves.json', 'survival/index.html', 'survival/maps.csv',
                            'survival/summary.csv', 'study/arrivals.csv', 'study/index.html', 'study/summary.csv',
                            'study/trace.json', 'study/transient.csv', 'study/transit.png']):
            digest.update((HERE/name).read_bytes())
        self.assertEqual(digest.hexdigest(), OLD)


OLD = '092d0aa97aab32b8a51c170b9c848b07f5e03f0bc361ccad3c256f0951898da0'

if __name__ == '__main__':
    unittest.main()
