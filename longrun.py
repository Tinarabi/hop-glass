"""Follow walks to 5000 ns and compare them with the mixture prediction. nm, ns, 300 K, 70 meV."""
import argparse
import csv
import json
import os
from pathlib import Path
import numpy as np
from followup import count_tail, save_csv
from hops import graph, track
from tail import (Spectrum, arrival_quantile, contact_weights, draw_counts, envelope, mixture,
                  time_quantile, violations, weights)

HORIZON = 5000
CHECKPOINTS = (500, 1000, 2000, 4000, 5000)
WIDTH, SIGMA = 8, .070
LEVEL = .01                 # simultaneous over all fresh arms and checkpoints
DRAWS, REPEATS = 200000, 4000
# name: (first map seed, first walk seed, maps, walks per map, film)
ARMS = {
    'development 10': (2400, 240000, 64, 24, 10),
    'development 16': (2400, 240000, 64, 24, 16),
    'coupled 10': (410000, 41000000, 128, 32, 10),
    'coupled 16': (410000, 41000000, 128, 32, 16),
    'separate 10': (420000, 42000000, 128, 32, 10),
    'separate 16': (430000, 43000000, 128, 32, 16),
}
FRESH = [a for a in ARMS if not a.startswith('development')]
ENVELOPE_SEED, BOOTSTRAP_SEED, SENSITIVITY_SEED = 440000, 450000, 460000
GRID = np.geomspace(1, 1e6, 2401)
TEMPERATURE, FIELD = 300, .020   # K, V/nm


def energies(arm, index):
    first, _, _, _, length = ARMS[arm]
    return np.random.default_rng(first+index).normal(0, SIGMA, (length+1, WIDTH))


def planes(rows, times):
    """Plane occupied at each time, the collector plane once collected."""
    entry = [r[0] for r in rows]
    x = [r[2][0] for r in rows]
    if rows[-1][3] is not None:
        entry.append(rows[-1][1])
        x.append(rows[-1][3][0])
    return [x[j-1] for j in np.searchsorted(entry, times, side='right')]


def follow(job):
    """All walks on one map. The finished file appears in one step or not at all."""
    arm, index, folder = job
    first, walk0, _, paths, length = ARMS[arm]
    plan = dict(arm=arm, map_seed=first+index, first_walk=walk0+1000*index, paths=paths,
                length_nm=length, horizon_ns=HORIZON, checkpoints=list(CHECKPOINTS), sigma_eV=SIGMA,
                width=WIDTH, temperature_K=TEMPERATURE, field_V_per_nm=FIELD)
    file = Path(folder)/f"{arm.replace(' ', '-')}-{index:03d}.json"
    if file.exists():
        saved = json.loads(file.read_text())
        if saved['plan'] == plan and len(saved['walks']) == paths:
            return saved
    links = graph(energies(arm, index), TEMPERATURE, FIELD)
    walks = []
    for path in range(paths):
        seed = plan['first_walk']+path
        rows = track(links, WIDTH, float(HORIZON), seed)
        last = rows[-1]
        hit = last[3] is not None and last[3][0] == length
        crossing = next((r[1] for r in rows if r[3] is not None and r[3][0] == 10), None)
        walks.append(dict(arm=arm, map_seed=first+index, walk_seed=seed, end_ns=last[1],
                          collected=int(hit), hops=len(rows)-int(last[3] is None),
                          last_x=last[2][0], last_y=last[2][1], last_wait_ns=last[1]-last[0],
                          plane10_ns=crossing,
                          **{f'x{t}': x for t, x in zip(CHECKPOINTS, planes(rows, CHECKPOINTS))}))
    saved = dict(plan=plan, walks=walks)
    part = file.with_suffix('.part')
    part.write_text(json.dumps(saved))
    os.replace(part, file)
    return saved


def collect(arm, chunks):
    """Arrival times by map and walk. Every planned walk must be there, finished or not."""
    first, walk0, maps, paths, length = ARMS[arm]
    rows = [w for c in chunks for w in c['walks']]
    planned = [walk0+1000*i+k for i in range(maps) for k in range(paths)]
    if [w['walk_seed'] for w in rows] != planned:
        raise ArithmeticError(f'{arm}: planned and recorded walks differ')
    ends = np.array([w['end_ns'] if w['collected'] else np.inf for w in rows])
    if any(w['end_ns'] != HORIZON for w in rows if not w['collected']):
        raise ArithmeticError(f'{arm}: an unfinished walk stopped before the horizon')
    for t in CHECKPOINTS:       # two separate records of the same count
        if sum(w[f'x{t}'] < length for w in rows) != (ends > t).sum():
            raise ArithmeticError(f'{arm}: checkpoint {t} disagrees with the arrival times')
    return rows, ends.reshape(maps, paths)


def limited(x):
    """Percentile interval in ns. A bound beyond the horizon stays open."""
    return [None if v > HORIZON else float(v) for v in np.quantile(x, [.025, .975], method='nearest')]


def resampled(ends, level, rng, by):
    m, n = ends.shape
    place = int(np.ceil(m*n*level-1e-9))-1
    out = np.empty(REPEATS)
    for b in range(REPEATS):
        if by == 'walks':
            x = np.take_along_axis(ends, rng.integers(0, n, (m, n)), axis=1)
        else:
            x = ends[rng.integers(0, m, m)]
        out[b] = np.partition(x.ravel(), place)[place]
    return out


def grid_quantile(curve, level):
    """Quantile of each row of a decreasing survival table, on the logarithmic time grid."""
    out = []
    for s in np.atleast_2d(curve):
        j = int(np.argmax(s <= 1-level))
        if j == 0:
            raise ArithmeticError('Time grid does not contain the quantile')
        f = (s[j-1]-(1-level))/(s[j-1]-s[j])
        out.append(np.exp(np.log(GRID[j-1])+f*np.log(GRID[j]/GRID[j-1])))
    return np.array(out)


def map_draws(m, rng):
    """Bootstrap weights: how often each map is drawn, divided by the number of maps."""
    return rng.multinomial(m, np.full(m, 1/m), REPEATS)/m


def interval(x):
    return [float(v) for v in np.quantile(x, [.025, .975])]


def analyse(arms, folder):
    folder.mkdir(exist_ok=True)
    cache = Path('.walks')
    cache.mkdir(exist_ok=True)
    jobs = [(arm, i, str(cache)) for arm in arms for i in range(ARMS[arm][2])]
    chunks = [follow(job) for job in jobs]
    ledger, checks, maps, quantiles, bands = [], [], [], [], {}
    ends, spectra, exact, table = {}, {}, {}, {}
    times = np.array(CHECKPOINTS, float)
    for k, arm in enumerate(arms):
        m, n, length = ARMS[arm][2:]
        rows, ends[arm] = collect(arm, [c for c in chunks if c['plan']['arm'] == arm])
        ledger += rows
        field = [energies(arm, i) for i in range(m)]
        spectra[arm] = [Spectrum(e) for e in field]
        p = exact[arm] = np.array([s.survival(times) for s in spectra[arm]])
        area = np.array([s.restricted_mean(times) for s in spectra[arm]])
        gone = np.array([s.absorbed(times) for s in spectra[arm]])
        table[arm] = np.array([s.survival(GRID) for s in spectra[arm]])
        family = len(FRESH) if arm in FRESH else 1
        band = bands[arm] = envelope(p, n, LEVEL/family, DRAWS,
                                     np.random.default_rng(ENVELOPE_SEED+list(ARMS).index(arm)))
        observed = np.array([(ends[arm] > t).mean() for t in times])
        bad = violations(observed, band)
        for j, t in enumerate(CHECKPOINTS):
            clipped = np.minimum(ends[arm], t)
            alive = int((ends[arm] > t).sum())
            checks.append(dict(
                arm=arm, length_nm=length, checkpoint_ns=t, maps=m, walks=m*n, at_risk=alive,
                collected=m*n-alive, observed=observed[j], model=p[:, j].mean(),
                residual_pp=100*(observed[j]-p[:, j].mean()),
                walk_se_pp=100*band['sd'][j], map_se_pp=100*p[:, j].std(ddof=1)/np.sqrt(m),
                low=band['low'][j], high=band['high'][j], critical=band['critical'],
                family_level=LEVEL/family, outside=int(bad[j]),
                count_p=count_tail(p[:, j], n, alive),
                rmst_observed_ns=clipped.mean(),
                rmst_walk_se_ns=np.sqrt(clipped.var(axis=1, ddof=1).sum()/n)/m,
                rmst_model_ns=area[:, j].mean(),
                worst_mass_error=abs(p[:, j]+gone[:, j]-1).max()))
        own = {q: np.array([time_quantile([s], q) for s in spectra[arm]]) for q in (.5, .9)}
        for i in range(m):
            maps.append(dict(arm=arm, length_nm=length, map_seed=ARMS[arm][0]+i, walks=n,
                             **{f'at_risk_{t}': int((ends[arm][i] > t).sum()) for t in CHECKPOINTS},
                             **{f'model_{t}': p[i, j] for j, t in enumerate(CHECKPOINTS)},
                             rmst_model_5000_ns=area[i, -1], p50_model_ns=own[.5][i], p90_model_ns=own[.9][i],
                             contact_weight=contact_weights(field)[i]))
        rng = np.random.default_rng(BOOTSTRAP_SEED+list(ARMS).index(arm))
        redrawn = map_draws(m, rng) @ table[arm]
        for q in (.5, .9):
            walks, both = [limited(resampled(ends[arm], q, rng, by)) for by in ('walks', 'maps')]
            spread = interval(grid_quantile(redrawn, q))
            without = grid_quantile((table[arm].sum(axis=0)-table[arm])/(m-1), q)
            for name, w in (('equal', weights(np.ones(m))), ('contact', contact_weights(field))):
                value = time_quantile(spectra[arm], q, w)
                equal = name == 'equal'
                seen = arrival_quantile(ends[arm].ravel(), q, HORIZON) if equal else None
                quantiles.append(dict(
                    arm=arm, length_nm=length, level=q, map_weights=name, effective_maps=1/(w**2).sum(),
                    model_ns=value, model_survival=float(mixture(spectra[arm], value, w)),
                    mean_of_map_quantiles_ns=float(w @ own[q]),
                    model_map_low_ns=spread[0] if equal else None, model_map_high_ns=spread[1] if equal else None,
                    drop_one_low_ns=without.min() if equal else None,
                    drop_one_high_ns=without.max() if equal else None,
                    observed_ns=seen,
                    observed_status=('reached' if seen else 'right-censored at 5000') if equal else 'not sampled',
                    walk_low_ns=walks[0] if equal else None, walk_high_ns=walks[1] if equal else None,
                    map_walk_low_ns=both[0] if equal else None, map_walk_high_ns=both[1] if equal else None))
    contrasts = [row for pair in (('development 10', 'development 16'), ('coupled 10', 'coupled 16'),
                                  ('separate 10', 'separate 16')) if pair[0] in arms
                 for row in contrast(pair, ends, exact, table)]
    save_csv(folder/'walks.csv', ledger)
    save_csv(folder/'checkpoints.csv', checks)
    save_csv(folder/'maps.csv', maps)
    save_csv(folder/'quantiles.csv', quantiles)
    save_csv(folder/'contrasts.csv', contrasts)
    if 'coupled 10' in arms:
        save_csv(folder/'transfer.csv', transfer(table))
    save_csv(folder/'sensitivity.csv', sensitivity())
    return dict(checkpoints=checks, quantiles=quantiles, contrasts=contrasts,
                curves=curves(ends, table), replays=replays(arms, ledger))


def contrast(pair, ends, exact, table):
    """Thicker minus thinner film. Paired by map when the maps are shared."""
    short, long = pair
    shared = ARMS[short][0] == ARMS[long][0]
    m = ARMS[short][2]
    rng = np.random.default_rng(BOOTSTRAP_SEED+100+list(ARMS).index(short))
    a = map_draws(m, rng)
    b = a if shared else map_draws(m, rng)
    kind = 'paired' if shared else 'unpaired'
    rows = []
    for j, t in enumerate(CHECKPOINTS):
        d = exact[long][:, j]-exact[short][:, j]
        low, high = interval(100*(b @ exact[long][:, j]-a @ exact[short][:, j]))
        rows.append(dict(
            design=kind, short=short, long=long, quantity=f'survival at {t} ns', unit='pp',
            model=100*d.mean(), low=low, high=high,
            observed=100*((ends[long] > t).mean()-(ends[short] > t).mean()),
            maps_below_zero=int((d < 0).sum()) if shared else None, maps=m,
            walks_out_of_order=int((ends[long] < ends[short]).sum()) if shared else None,
            both_collected=int(np.isfinite(ends[long]).sum()) if shared else None))
    for q in (.5, .9):
        ratio = grid_quantile(b @ table[long], q)/grid_quantile(a @ table[short], q)
        low, high = interval(ratio)
        seen = [arrival_quantile(ends[x].ravel(), q, HORIZON) for x in (long, short)]
        rows.append(dict(
            design=kind, short=short, long=long, quantity=f'p{100*q:.0f} ratio', unit='1',
            model=float(grid_quantile(table[long].mean(axis=0), q)[0]/grid_quantile(table[short].mean(axis=0), q)[0]),
            low=low, high=high, observed=seen[0]/seen[1] if all(seen) else None,
            maps_below_zero=None, maps=m, walks_out_of_order=None, both_collected=None))
    return rows


def transfer(table):
    """Does the quantile of the 64 development maps predict that of fresh maps?"""
    rows = []
    for k, arm in enumerate(FRESH):
        old = 'development '+arm.split()[1]
        rng = np.random.default_rng(BOOTSTRAP_SEED+200+k)
        a, b = map_draws(len(table[old]), rng), map_draws(len(table[arm]), rng)
        for q in (.5, .9):
            before, after = [float(grid_quantile(table[x].mean(axis=0), q)[0]) for x in (old, arm)]
            low, high = interval(grid_quantile(b @ table[arm], q)/grid_quantile(a @ table[old], q))
            rows.append(dict(arm=arm, level=q, development_ns=before, fresh_ns=after,
                             ratio=after/before, low=low, high=high, one_inside=int(low <= 1 <= high)))
    return rows


def sensitivity(repeats=2000):
    """How often one arm of 64 maps and 64 walks leaves its band when the walks follow another law."""
    cases = [('same model', {}), ('field 5% low', dict(field=.019)), ('field 10% low', dict(field=.018)),
             ('295 K', dict(temperature=295.)), ('half collector rate', dict(collector=.5)),
             ('reversed field', dict(field=-.020))]
    rows = []
    for length in (10, 16):
        arm = f'development {length}'
        field = [energies(arm, i) for i in range(64)]
        law = lambda **k: np.clip([Spectrum(e, **k).survival(CHECKPOINTS) for e in field], 0, 1)
        rng = np.random.default_rng(SENSITIVITY_SEED+length)
        band = envelope(law(), 64, LEVEL/len(FRESH), DRAWS, rng)
        for name, change in cases:
            p = law(**change)
            sample = draw_counts(p, 64, repeats, rng)/4096
            rows.append(dict(length_nm=length, walks_follow=name, repeats=repeats,
                             flagged=float(violations(sample, band).any(axis=1).mean()),
                             largest_shift_pp=100*max(p.mean(axis=0)-band['centre'], key=abs),
                             p90_ns=time_quantile([Spectrum(e, **change) for e in field], .9)))
    return rows


def curves(ends, table):
    pick = slice(0, 1741, 10)           # 1 ns to about 22 us
    out = dict(time_ns=GRID[pick].tolist())
    for arm in ends:
        out[arm] = dict(model=table[arm].mean(axis=0)[pick].tolist(),
                        observed=[float((ends[arm] > t).mean()) if t <= HORIZON else None for t in GRID[pick]])
    return out


def replays(arms, ledger):
    """Two walks through the thicker film. Chosen after the run by the rule in the design."""
    arm = 'coupled 16' if 'coupled 16' in arms else 'development 16'
    rows = [w for w in ledger if w['arm'] == arm]
    end = np.array([w['end_ns'] for w in rows])
    wait = np.array([0 if w['collected'] else w['last_wait_ns'] for w in rows])
    out = []
    for name, k in (('Median restricted time', np.argmin(abs(end-np.median(end)))),
                    ('Longest unfinished wait', np.argmax(wait))):
        w = rows[int(k)]
        index = w['map_seed']-ARMS[arm][0]
        e = energies(arm, index)
        steps = track(graph(e, 300), WIDTH, float(HORIZON), w['walk_seed'])
        out.append(dict(name=name, arm=arm, map_seed=w['map_seed'], walk_seed=w['walk_seed'],
                        end_ns=w['end_ns'], collected=w['collected'], plane10_ns=w['plane10_ns'],
                        energy_meV=np.round(1000*e, 1).tolist(),
                        map_model=Spectrum(e).survival(CHECKPOINTS).tolist(),
                        steps=[[round(s[0], 3), *s[2]] for s in steps]))
    return out


def figure(folder, data):
    import matplotlib.pyplot as plt
    fig, axes = plt.subplots(1, 2, figsize=(9.4, 4.4), sharey=True, layout='constrained')
    c, t = data['curves'], np.array(data['curves']['time_ns'])
    for ax, length in zip(axes, (10, 16)):
        arm = f'coupled {length}'
        y = 100*np.array(c[arm]['model'])
        seen = t <= HORIZON
        ax.plot(t[seen], y[seen], color='#8b311f', lw=1.6, label='Mixture model, inside follow-up')
        ax.plot(t[~seen], y[~seen], color='#8b311f', lw=1.6, ls=':', label='Mixture model, beyond 5000 ns')
        rows = [r for r in data['checkpoints'] if r['arm'] == arm]
        x = [r['checkpoint_ns'] for r in rows]
        ax.errorbar(x, [50*(r['low']+r['high']) for r in rows], yerr=[50*(r['high']-r['low']) for r in rows],
                    fmt='none', ecolor='#7fb8a4', elinewidth=7, label='Simultaneous 99% band')
        ax.scatter(x, [100*r['observed'] for r in rows], color='#006954', s=22, zorder=3, label='4096 walks')
        q = next(r for r in data['quantiles'] if r['arm'] == arm and r['level'] == .9 and r['map_weights'] == 'equal')
        ax.axhline(10, color='#87929e', lw=.8)
        ax.axvline(500, color='#87929e', lw=.8, ls='--')
        ax.text(480, 3, 'old cutoff', ha='right', color='#355659', fontsize=9)
        ax.plot(q['model_ns'], 10, marker='v', color='#152f39', ms=8, ls='none', label='Model p90')
        seen = 'not reached' if q['observed_ns'] is None else f"{q['observed_ns']:.0f} ns"
        ax.set_title(f"{length} nm film. p90: model {q['model_ns']:.0f} ns, walks {seen}", loc='left', fontsize=10.5)
        ax.set(xscale='log', xlim=(20, 20000), ylim=(0, 103), xlabel='Time since injection (ns)')
        ax.spines[['top', 'right']].set_visible(False)
    axes[0].set_ylabel('Still in film (%)')
    axes[0].legend(loc='upper right', frameon=False, fontsize=8.5)
    fig.suptitle('Simulated walks on 128 fresh landscapes, 300 K, 70 meV, 20 MV/m', fontsize=11)
    fig.savefig(folder/'tail.png', dpi=170)
    plt.close(fig)


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--quick', action='store_true', help='development maps only, into quick-tail/')
    quick = parser.parse_args().quick
    out = Path('quick-tail' if quick else 'tail')
    result = analyse([a for a in ARMS if a not in FRESH] if quick else list(ARMS), out)
    for r in result['checkpoints']:
        print(f"{r['arm']:15} {r['checkpoint_ns']:5} ns  at risk {r['at_risk']:4}/{r['walks']}  "
              f"walks {100*r['observed']:6.2f}%  model {100*r['model']:6.2f}%  {'OUTSIDE' if r['outside'] else 'inside'}")
    if not quick:
        raw = json.dumps(result, allow_nan=False, separators=(',', ':'))
        (out/'results.json').write_text(raw+'\n')
        figure(out, result)
        view = Path('tail.in').read_text().replace('/*DATA*/null', raw)
        (out/'index.html').write_text(view)
