"""Checks of the cold and Laplace cases against seeds, tables and a separate transform."""
import csv
import json
import math
import re
import unittest
from pathlib import Path
import numpy as np
import page
import reference
import swap
import transfer
from hops import graph, track
from tail import Spectrum, arrival_quantile, mixture


def table(name):
    with (Path('transfer')/name).open() as stream:
        return list(csv.DictReader(stream))


def split(text):
    """Text with every decimal cut out, and the decimals. Other NumPy versions change the last digits."""
    decimal = r'-?\d+\.\d+(?:e[-+]?\d+)?'
    return re.sub(decimal, '#', text), np.array([float(v) for v in re.findall(decimal, text)])


class Law(unittest.TestCase):
    def test_two_transforms(self):
        for law in ('gaussian', 'laplace'):
            u = np.random.default_rng(1).random((17, 8))
            other = np.array([[reference.site(v, law) for v in row] for row in u])
            self.assertLess(abs(other-transfer.energies(law, 1)).max(), 1e-13)

    def test_equal_spread_and_rank(self):
        a, b = [np.array([transfer.energies(law, 900+i) for i in range(400)]).ravel() for law in ('gaussian', 'laplace')]
        for x, fourth in ((a, 3), (b, 6)):
            self.assertAlmostEqual(x.std(), .070, delta=.001)
            self.assertAlmostEqual(((x/x.std())**4).mean(), fourth, delta=.05*fourth+.1)
        self.assertTrue(np.array_equal(np.argsort(a), np.argsort(b)))

    def test_unknown_law(self):
        with self.assertRaises(ValueError):
            transfer.energies('cauchy', 1)


class Saved(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.checks, cls.quantiles, cls.ratios, cls.walks = [table(f'{n}.csv') for n in ('checkpoints', 'quantiles', 'ratios', 'walks')]
        number = lambda v: float(v) if v else math.inf
        cls.ends = {f'{c} {x}': np.array([number(w[f'plane{x}_ns']) for w in cls.walks if w['case'] == c])
                    for c in transfer.CASES for x in transfer.FILMS}
        cls.maps = {f'{c} {x}': [Spectrum(transfer.energies(law, seed+i, 16)[:x+1], t) for i in range(128)]
                    for c, (seed, _, law, t) in transfer.CASES.items() for x in transfer.FILMS}

        cls.plain = {c: {x: [Spectrum(transfer.energies('gaussian', seed+i)[:x+1]) for i in range(128)] for x in transfer.FILMS}
                     for c, (seed, _, _, _) in transfer.CASES.items()}

    def test_swap(self):
        rows, deep = swap.table()
        saved = table('swap.csv')
        new, old = [split('\n'.join(','.join(map(str, r.values())) for r in t)) for t in (rows, saved)]
        self.assertEqual(new[0], old[0])
        np.testing.assert_allclose(new[1], old[1], rtol=1e-8, atol=0)
        self.assertAlmostEqual(deep, .890625, delta=1e-12)
        article = Path('article.md').read_text()
        self.assertIn(f'on average {deep:.1f} of them are deep', article)
        self.assertIn(f'about one site in {round(128/deep, -1):.0f}', article)
        self.assertIn(f'{deep:.1f} per 16 nm film on average', Path('NOTES.md').read_text())
        self.assertIn('outside its band at all 20', article)
        self.assertIn('nothing after it', article)
        for r, label in zip(rows[4:], ('Gaussian', 'Gaussian, deep sites taken from Laplace', 'Laplace, those sites made Gaussian', 'Laplace')):
            v = r['p90_model_ns']
            self.assertIn(f"| {label} | {f'{v:,.0f}' if v >= 1e4 else f'{v:.0f}'} |", article)

    def test_early_crossing(self):
        gap = lambda t: mixture(self.maps['laplace 16'], t)-mixture(self.plain['laplace'][16], t)
        self.assertLess(gap(330), 0)
        self.assertGreater(gap(345), 0)
        self.assertAlmostEqual(100*min(gap(t) for t in range(100, 300, 5)), -2.13, delta=.01)
        self.assertIn('until about 340 ns, by up to 2.1 points', Path('article.md').read_text())

    def test_plan(self):
        self.assertEqual(transfer.CASES, {'cold': (510000, 51000000, 'gaussian', 270.),
                                          'laplace': (520000, 52000000, 'laplace', 300.)})
        self.assertEqual((transfer.MAPS, transfer.WALKS, transfer.HORIZON, transfer.LEVEL), (128, 32, 5000, .01))
        for case, (seed, walk, _, _) in transfer.CASES.items():
            rows = [(int(w['map_seed']), int(w['walk_seed'])) for w in self.walks if w['case'] == case]
            self.assertEqual(rows, [(seed+i, walk+1000*i+k) for i in range(128) for k in range(32)])

    def test_walks_from_seeds(self):
        for case, (seed, walk, law, t) in transfer.CASES.items():
            for i, k in ((0, 3), (77, 31)):
                rows = track(graph(transfer.energies(law, seed+i), t), 8, 5000., walk+1000*i+k)
                for x in transfer.FILMS:
                    first = next((r[1] for r in rows if r[3] is not None and r[3][0] == x), math.inf)
                    self.assertEqual(self.ends[f'{case} {x}'][32*i+k], first)

    def test_follow(self):
        for case, (seed, walk, law, t) in transfer.CASES.items():
            ends = transfer.follow(transfer.energies(law, seed+5), t, walk+5000, 3)
            for f, x in enumerate(transfer.FILMS):
                self.assertTrue(np.array_equal(ends[:, f], self.ends[f'{case} {x}'][160:163]))

    def test_thick_after_thin(self):
        for case in transfer.CASES:
            thin, thick = self.ends[f'{case} 10'], self.ends[f'{case} 16']
            seen = np.isfinite(thick)
            self.assertTrue(np.all(thick[seen] > thin[seen]))
            self.assertTrue(np.all(np.isinf(thick[np.isinf(thin)])))

    def test_checkpoints(self):
        self.assertEqual(len(self.checks), 20)
        for r in self.checks:
            t, ends = int(r['checkpoint_ns']), self.ends[r['arm']]
            self.assertEqual(int(r['at_risk']), (ends > t).sum())
            self.assertEqual(int(r['at_risk'])+int(r['collected']), 4096)
            p = np.array([s.survival(t) for s in self.maps[r['arm']]])
            self.assertAlmostEqual(float(r['model']), p.mean(), delta=1e-10)
            half = float(r['critical'])*math.sqrt((p*(1-p)).sum()*32)/4096
            self.assertTrue(3.35 < float(r['critical']) < 3.6)
            self.assertAlmostEqual(float(r['high'])-float(r['low']), 2*half, delta=1e-10)
            self.assertEqual(int(r['outside']), int(abs(float(r['observed'])-p.mean()) > half))
            self.assertLess(float(r['worst_mass_error']), 1e-9)
            case, x = r['arm'].split()
            old = self.plain[case]
            self.assertAlmostEqual(float(r['old_condition']), np.mean([s.survival(t) for s in old[int(x)]]), delta=1e-10)

    def test_quantiles(self):
        self.assertEqual(len(self.quantiles), 8)
        for r in self.quantiles:
            level, t = float(r['level']), float(r['model_ns'])
            self.assertAlmostEqual(mixture(self.maps[r['arm']], t), 1-level, delta=1e-6)
            seen = arrival_quantile(self.ends[r['arm']], level, 5000)
            self.assertEqual(r['observed_ns'], '' if seen is None else str(seen))
            self.assertEqual(r['observed_status'], 'right-censored at 5000' if seen is None else 'reached')
            self.assertTrue(float(r['model_map_low_ns']) < t < float(r['model_map_high_ns']))

    def test_ratios(self):
        self.assertEqual(len(self.ratios), 8)
        for r in self.ratios:
            case, x = r['arm'].split()
            old = [Spectrum(transfer.energies('gaussian', transfer.CASES[case][0]+i)[:int(x)+1]) for i in range(128)]
            self.assertAlmostEqual(mixture(old, float(r['gaussian_300K_same_sites_ns'])), 1-float(r['level']), delta=1e-6)
            self.assertAlmostEqual(float(r['ratio']), float(r['new_ns'])/float(r['gaussian_300K_same_sites_ns']), delta=1e-12)
            self.assertEqual(int(r['one_inside']), int(float(r['low']) <= 1 <= float(r['high'])))

    def test_reference(self):
        rows = table('reference.csv')
        self.assertEqual({r['quantity'] for r in rows}, {'survival', 'quantile residual'})
        self.assertEqual({r['limit'] for r in rows}, {'1e-09', '1e-06'})
        self.assertTrue(all(r['passed'] == '1' and float(r['largest_difference']) <= float(r['limit']) for r in rows))

    def test_quoted_numbers(self):
        text = Path('NOTES.md').read_text(), Path('article.md').read_text()
        q = {(r['arm'], r['level']): r for r in self.quantiles}
        ratio = {(r['arm'], r['level']): r for r in self.ratios}
        show = lambda v: f'{float(v):,.0f}' if float(v) >= 1e4 else f'{float(v):.0f}'
        for arm, label in (('cold 10', '270 K, 10 nm'), ('cold 16', '270 K, 16 nm'), ('laplace 10', 'Laplace, 10 nm'), ('laplace 16', 'Laplace, 16 nm')):
            r = q[arm, '0.9']
            seen = show(r['observed_ns']) if r['observed_ns'] else 'not reached'
            row = f"| {label} | {show(r['model_ns'])} | {seen} | {show(ratio[arm, '0.9']['gaussian_300K_same_sites_ns'])} |"
            self.assertIn(row, text[0])
        for arm, label in (('cold 16', '270 K, Gaussian'), ('laplace 16', '300 K, Laplace')):
            left = next(r for r in self.checks if r['arm'] == arm and r['checkpoint_ns'] == '5000')
            self.assertIn(f"| {label} | {show(q[arm, '0.5']['model_ns'])} | {show(q[arm, '0.9']['model_ns'])} | not reached, {100*float(left['observed']):.1f}% inside", text[1])
        big = ratio['laplace 16', '0.9']
        self.assertEqual([f'{float(big[k]):.1f}' for k in ('ratio', 'low', 'high')], ['8.5', '5.5', '13.4'])
        self.assertIn('90th percentile by 8.5 (95% interval 5.5 to 13.4)', text[0])
        self.assertIn('90th percentile by 8.5, with a 95% interval of 5.5 to 13.4', text[1])
        for arm, level, value in (('cold 16', '0.5', '1.64'), ('cold 16', '0.9', '2.08'), ('laplace 16', '0.5', '1.60'), ('laplace 10', '0.5', '1.19')):
            self.assertEqual(f"{float(ratio[arm, level]['ratio']):.2f}", value)
            self.assertIn(value, text[1])
        self.assertEqual(f"{float(ratio['laplace 10', '0.9']['ratio']):.1f}", '5.6')
        self.assertEqual(sum(int(r['outside']) for r in self.checks), 0)
        self.assertEqual(sum(int(r['outside_old_condition']) for r in self.checks), 20)
        gap = [100*(float(r['observed'])-float(r['old_condition'])) for r in self.checks]
        self.assertEqual((f'{min(gap):.1f}', f'{max(gap):.0f}'), ('3.7', '21'))
        self.assertIn('They sat 3.7 to 21 percentage points above its curve', text[1])
        wide = q['laplace 16', '0.9']
        self.assertIn(f"95% interval of {float(wide['model_map_low_ns'])/1000:.0f} to {float(wide['model_map_high_ns'])/1000:.0f} µs", text[1])
        self.assertIn(f"90th percentile of {float(q['cold 10', '0.9']['observed_ns']):.0f} ns", text[1])
        self.assertIn(f"keeps its {float(q['cold 10', '0.9']['model_ns']):.0f} ns", text[1])
        self.assertIn(f"{float(q['cold 10', '0.5']['model_ns']):.0f} ns against {float(q['laplace 10', '0.5']['model_ns']):.0f} ns", text[1])
        self.assertIn(f"about {float(ratio['laplace 16', '0.9']['gaussian_300K_same_sites_ns'])/1000:.1f} µs", text[1])
        deep = .5*math.exp(-3*math.sqrt(2)), .5*math.erfc(3/math.sqrt(2))
        self.assertIn(f'{deep[0]/deep[1]:.1f} times as common, {100*deep[0]:.2f}% instead of {100*deep[1]:.2f}%', text[1])

    def test_page_names_the_conditions(self):
        t = Path('tail.in').read_text()
        self.assertIn("new Option('128 fresh, colder: 270 K','cold')", t)
        self.assertIn("new Option('128 fresh, heavier-tailed disorder','laplace')", t)
        self.assertIn("==='cold'?270:300} K", t)
        self.assertIn("==='laplace'?'Laplace':'Gaussian'} disorder", t)
        self.assertIn('reached=r.observed<=.1;', t)

    def test_demo_is_built_from_the_tables(self):
        raw = json.dumps(page.data(), allow_nan=False, separators=(',', ':'))
        new, old = split(page.links(Path('tail.in').read_text()).replace('/*DATA*/null', raw)), split(Path('demo/index.html').read_text())
        self.assertEqual(new[0], old[0])
        np.testing.assert_allclose(new[1], old[1], rtol=1e-8, atol=1e-12)

    def test_local_links(self):
        for name in ('README.md', 'NOTES.md', 'article.md', 'methods.md'):
            for link in re.findall(r'\]\(([^)#]+)', Path(name).read_text()):
                if not link.startswith('http'):
                    self.assertTrue(Path(link).exists(), f'{name}: {link}')


if __name__ == '__main__':
    unittest.main()
