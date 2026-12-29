"""Second route to the saved numbers. Imports nothing from the walk or from the spectral solver.

Outgoing rates are listed site by site, the survival of each start site is
stepped backward as u' = Q u, u(0) = 1, and the restricted mean comes from the
linear system Q m = u - 1. Pass a results folder, tail (default) or transfer.
"""
import csv
import math
import sys
from pathlib import Path
import numpy as np

KB = 8.617333262145e-5


def outgoing(energy, field=.020, temperature=300.):
    """Generator with the transverse coordinate running slowest."""
    planes, width = energy.shape
    length = planes-1
    q = np.zeros((length*width, length*width))
    beta = 1/(KB*temperature)
    for y in range(width):
        for x in range(length):
            i = y*length+x
            for to_x, to_y in ((x+1, y), (x-1, y), (x, (y+1) % width), (x, (y-1) % width)):
                if to_x < 0:
                    continue
                climb = energy[to_x, to_y]-energy[x, y]-field*(to_x-x)
                rate = math.exp(-beta*climb) if climb > 0 else 1.
                q[i, i] -= rate
                if to_x < length:
                    q[i, to_y*length+to_x] += rate
    return q


def step(q, t):
    """exp(Q t) from nonnegative terms only, then repeated squaring."""
    n = len(q)
    halvings = max(0, math.ceil(math.log2(4*t)))
    h = 4*t/2**halvings
    hop = np.eye(n)+q/4
    out = np.eye(n)
    for k in range(24, 0, -1):
        out = np.eye(n)+hop @ out*(h/k)
    out *= math.exp(-h)
    for _ in range(halvings):
        out = out @ out
    return out


def survivors(q, t):
    return step(q, t) @ np.ones(len(q))


def injected(u, length):
    """Average over the entrance sites."""
    return u[::length].mean()


def check(folder):
    maps = list(csv.DictReader((folder/'maps.csv').open()))
    quantiles = list(csv.DictReader((folder/'quantiles.csv').open()))
    old = {(int(r['length_nm']), int(r['map_seed']), int(r['horizon_ns'])): r
           for r in csv.DictReader(Path('survival/maps.csv').open())}
    times = (500, 1000, 2000, 4000, 5000)
    worst = dict.fromkeys(('survival', 'restricted mean (ns)', 'archived survival',
                           'archived restricted mean (ns)', 'quantile residual'), 0.)
    found = 0
    for arm in dict.fromkeys(r['arm'] for r in maps):
        rows = [r for r in maps if r['arm'] == arm]
        wanted = [r for r in quantiles if r['arm'] == arm]
        at_quantile = np.zeros((len(rows), len(wanted)))
        for i, r in enumerate(rows):
            length, seed = int(r['length_nm']), int(r['map_seed'])
            q = outgoing(np.random.default_rng(seed).normal(0, .070, (length+1, 8)))
            e500, ones = step(q, 500), np.ones(8*length)
            u, now = ones, 0
            for t in times:
                while now < t:
                    u, now = e500 @ u, now+500
                worst['survival'] = max(worst['survival'], abs(injected(u, length)-float(r[f'model_{t}'])))
                if t == 500 and (length, seed, 500) in old:
                    found += 1
                    past = old[length, seed, 500]
                    mean = injected(np.linalg.solve(q, u-1), length)
                    worst['archived survival'] = max(worst['archived survival'], abs(injected(u, length)-float(past['exact'])))
                    worst['archived restricted mean (ns)'] = max(worst['archived restricted mean (ns)'], abs(mean-float(past['rmst_exact_ns'])))
            mean = injected(np.linalg.solve(q, u-1), length)
            worst['restricted mean (ns)'] = max(worst['restricted mean (ns)'], abs(mean-float(r['rmst_model_5000_ns'])))
            for j, w in enumerate(wanted):
                at_quantile[i, j] = injected(survivors(q, float(w['model_ns'])), length)
        for j, w in enumerate(wanted):
            weight = np.array([1. if w['map_weights'] == 'equal' else float(r['contact_weight']) for r in rows])
            left = weight @ at_quantile[:, j]/weight.sum()
            worst['quantile residual'] = max(worst['quantile residual'], abs(left-(1-float(w['level']))))
        print(arm, len(rows), 'maps done', flush=True)
    if found != 128:
        raise SystemExit(f'Only {found} of 128 archived maps were compared')
    return report(folder, worst, (1e-9, 1e-6, 1e-9, 1e-6, 1e-6))


def report(folder, worst, limits):
    limits = dict(zip(worst, limits))
    with (folder/'reference.csv').open('w', newline='') as stream:
        out = csv.writer(stream, lineterminator='\n')
        out.writerow(['quantity', 'largest_difference', 'limit', 'passed'])
        for name, value in worst.items():
            out.writerow([name, f'{value:.1e}', limits[name], int(value <= limits[name])])
            print(f'{name}: {value:.1e} (limit {limits[name]:g})')
    return all(worst[k] <= limits[k] for k in worst)


def site(u, law, sd=.070):
    """Energy with cumulative probability u. Newton steps on erf, or the two branches of the Laplace law."""
    if law == 'laplace':
        b = sd/math.sqrt(2)
        return b*math.log(2*u) if u < .5 else -b*math.log(2*(1-u))
    z = 0.
    for _ in range(60):
        move = (.5*math.erfc(-z/math.sqrt(2))-u)*math.sqrt(2*math.pi)*math.exp(min(z*z/2, 50))
        z -= max(-.5, min(.5, move))
        if abs(move) < 1e-14:
            break
    return sd*z


def check_transfer(folder):
    """Arm averages and quantiles of the transfer study from maps rebuilt here."""
    checks = list(csv.DictReader((folder/'checkpoints.csv').open()))
    quantiles = list(csv.DictReader((folder/'quantiles.csv').open()))
    seeds = {'cold': 510000, 'laplace': 520000}
    worst = {'survival': 0., 'quantile residual': 0.}
    for arm in dict.fromkeys(r['arm'] for r in checks):
        rows = [r for r in checks if r['arm'] == arm]
        wanted = [r for r in quantiles if r['arm'] == arm]
        length, maps, law = int(rows[0]['length_nm']), int(rows[0]['maps']), rows[0]['law']
        alive, late = np.zeros(len(rows)), np.zeros(len(wanted))
        for i in range(maps):
            u = np.random.default_rng(seeds[arm.split()[0]]+i).random((17, 8))
            energy = np.array([[site(v, law) for v in line] for line in u])[:length+1]
            q = outgoing(energy, temperature=float(rows[0]['temperature_K']))
            e500, left, now = step(q, 500), np.ones(len(q)), 0
            for j, r in enumerate(rows):
                while now < int(r['checkpoint_ns']):
                    left, now = e500 @ left, now+500
                alive[j] += injected(left, length)/maps
            for j, w in enumerate(wanted):
                late[j] += injected(survivors(q, float(w['model_ns'])), length)/maps
        worst['survival'] = max(worst['survival'], *abs(alive-[float(r['model']) for r in rows]))
        worst['quantile residual'] = max(worst['quantile residual'], *abs(late-[1-float(w['level']) for w in wanted]))
        print(arm, maps, 'maps done', flush=True)
    return report(folder, worst, (1e-9, 1e-6))


if __name__ == '__main__':
    name = Path(sys.argv[1] if len(sys.argv) > 1 else 'tail')
    raise SystemExit(0 if (check_transfer if name.name.endswith('transfer') else check)(name) else 1)
