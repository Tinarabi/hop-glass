"""Does the prediction survive a colder film and a different disorder law? nm, ns, eV, K.

Every map starts from uniform numbers u. The same u gives a Gaussian and a Laplace
map with equal mean and standard deviation, so the two laws are compared site by site.
"""
import argparse
import json
import math
from pathlib import Path
from statistics import NormalDist
import numpy as np
from followup import save_csv
from hops import graph, track
from longrun import (CHECKPOINTS, DRAWS, GRID, HORIZON, LEVEL, SIGMA, WIDTH, grid_quantile,
                     interval, limited, map_draws, resampled)
from tail import Spectrum, arrival_quantile, envelope, time_quantile, violations

FILMS = (10, 16)
# name: (first map seed, first walk seed, disorder law, temperature)
CASES = {'cold': (510000, 51000000, 'gaussian', 270.),
         'laplace': (520000, 52000000, 'laplace', 300.)}
MAPS, WALKS = 128, 32
ENVELOPE_SEED, BOOTSTRAP_SEED = 540000, 550000


def energies(law, seed, length=16):
    """Site energies with zero mean and standard deviation SIGMA under either law."""
    u = np.random.default_rng(seed).random((length+1, WIDTH))
    if law == 'gaussian':
        return SIGMA*np.vectorize(NormalDist().inv_cdf)(u)
    if law == 'laplace':        # density exp(-|e|/b)/(2b) has variance 2 b^2
        return -SIGMA/math.sqrt(2)*np.sign(u-.5)*np.log1p(-2*abs(u-.5))
    raise ValueError('Unknown disorder law')


def follow(energy, temperature, walk0, walks):
    """One walk through the 16 nm film gives both arrival times. Infinity means still inside."""
    links = graph(energy, temperature)
    out = []
    for k in range(walks):
        rows = track(links, WIDTH, float(HORIZON), walk0+k)
        if rows[-1][3] is None and rows[-1][1] != HORIZON:
            raise ArithmeticError('An unfinished walk stopped before the horizon')
        out.append([next((r[1] for r in rows if r[3] is not None and r[3][0] == x), math.inf) for x in FILMS])
    return np.array(out)


def study(cases, maps, walks):
    checks, quantiles, ratios, ledger, curves = [], [], [], [], dict(time_ns=GRID[:1741:10].tolist())
    times = np.array(CHECKPOINTS, float)
    for case, (map0, walk0, law, temperature) in cases.items():
        c = list(CASES).index(case)
        field = [energies(law, map0+i) for i in range(maps)]
        plain = [energies('gaussian', map0+i) for i in range(maps)]
        ends = np.array([follow(e, temperature, walk0+1000*i, walks) for i, e in enumerate(field)])
        for i in range(maps):
            for k in range(walks):
                ledger.append(dict(case=case, map_seed=map0+i, walk_seed=walk0+1000*i+k,
                                   **{f'plane{x}_ns': None if math.isinf(t) else t for x, t in zip(FILMS, ends[i, k])}))
        for f, length in enumerate(FILMS):
            arm, t = f'{case} {length}', ends[:, :, f]
            real = [Spectrum(e[:length+1], temperature) for e in field]
            base = [Spectrum(e[:length+1], 300.) for e in plain]     # the condition already studied
            p, wrong = [np.array([s.survival(times) for s in x]) for x in (real, base)]
            gone = np.array([s.absorbed(times) for s in real])
            band = envelope(p, walks, LEVEL/4, DRAWS, np.random.default_rng(ENVELOPE_SEED+10*c+f))
            # The adverse control judges the same walks by the condition they do not follow.
            other = envelope(wrong, walks, LEVEL/4, DRAWS, np.random.default_rng(ENVELOPE_SEED+100+10*c+f))
            seen = np.array([(t > x).mean() for x in times])
            for j, x in enumerate(CHECKPOINTS):
                alive = int((t > x).sum())
                checks.append(dict(
                    arm=arm, length_nm=length, law=law, temperature_K=temperature, checkpoint_ns=x,
                    maps=maps, walks=t.size, at_risk=alive, collected=t.size-alive, observed=seen[j],
                    model=p[:, j].mean(), low=band['low'][j], high=band['high'][j], critical=band['critical'],
                    outside=int(violations(seen, band)[j]), old_condition=wrong[:, j].mean(),
                    outside_old_condition=int(violations(seen, other)[j]),
                    worst_mass_error=abs(p[:, j]+gone[:, j]-1).max()))
            table, old = [np.array([s.survival(GRID) for s in x]) for x in (real, base)]
            rng = np.random.default_rng(BOOTSTRAP_SEED+10*c+f)
            draw = map_draws(maps, rng)
            for q in (.5, .9):
                value, before = time_quantile(real, q), time_quantile(base, q)
                reached = arrival_quantile(t.ravel(), q, HORIZON)
                spread = interval(grid_quantile(draw @ table, q))
                path = limited(resampled(t, q, rng, 'walks'))
                quantiles.append(dict(
                    arm=arm, length_nm=length, level=q, maps=maps, model_ns=value,
                    model_map_low_ns=spread[0], model_map_high_ns=spread[1],
                    mean_of_map_quantiles_ns=float(np.mean([time_quantile([s], q) for s in real])),
                    observed_ns=reached, walk_low_ns=path[0], walk_high_ns=path[1],
                    observed_status='reached' if reached else 'right-censored at 5000'))
                low, high = interval(grid_quantile(draw @ table, q)/grid_quantile(draw @ old, q))
                ratios.append(dict(arm=arm, level=q, new_ns=value, gaussian_300K_same_sites_ns=before,
                                   ratio=value/before, low=low, high=high, one_inside=int(low <= 1 <= high)))
            curves[arm] = dict(model=table.mean(axis=0)[:1741:10].tolist(), old=old.mean(axis=0)[:1741:10].tolist(),
                               observed=[float((t > x).mean()) if x <= HORIZON else None for x in GRID[:1741:10]])
    return dict(checkpoints=checks, quantiles=quantiles, ratios=ratios, curves=curves), ledger


def part(case):
    """One condition, computed once. Delete .walks/ to start over."""
    file = Path('.walks')/f'transfer-{case}.json'
    plan = [case, *CASES[case], MAPS, WALKS, HORIZON, SIGMA, WIDTH, DRAWS]
    if file.exists():
        saved = json.loads(file.read_text())
        if saved['plan'] == plan:
            return saved['result'], saved['ledger']
    result, ledger = study({case: CASES[case]}, MAPS, WALKS)
    file.parent.mkdir(exist_ok=True)
    file.with_suffix('.new').write_text(json.dumps(dict(plan=plan, result=result, ledger=ledger), allow_nan=False))
    file.with_suffix('.new').replace(file)
    return result, ledger


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--quick', action='store_true', help='8 pilot maps, 8 walks each, into quick-transfer/')
    parser.add_argument('--case', choices=CASES, help='compute one condition only and keep it in .walks/')
    options = parser.parse_args()
    quick = options.quick
    pilot = {k: (500000, 50000000, *v[2:]) for k, v in CASES.items()}
    if quick:
        result, ledger = study(pilot, 8, 8)
    else:
        parts = [part(case) for case in ([options.case] if options.case else CASES)]
        if options.case:
            raise SystemExit
        result = {k: sum((p[0][k] for p in parts), []) for k in ('checkpoints', 'quantiles', 'ratios')}
        result['curves'] = parts[0][0]['curves'] | parts[1][0]['curves']
        ledger = sum((p[1] for p in parts), [])
    out = Path('quick-transfer' if quick else 'transfer')
    out.mkdir(exist_ok=True)
    for name in ('checkpoints', 'quantiles', 'ratios'):
        save_csv(out/f'{name}.csv', result[name])
    save_csv(out/'walks.csv', ledger)
    (out/'results.json').write_text(json.dumps(result, allow_nan=False, separators=(',', ':'))+'\n')
    for r in result['checkpoints']:
        print(f"{r['arm']:11} {r['checkpoint_ns']:5} ns  at risk {r['at_risk']:4}/{r['walks']}  walks {100*r['observed']:6.2f}%  "
              f"model {100*r['model']:6.2f}%  {'OUTSIDE' if r['outside'] else 'inside'}  old condition {100*r['old_condition']:6.2f}%")
