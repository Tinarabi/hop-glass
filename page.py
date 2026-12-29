"""Build the page and the article figures from the saved tables. Seconds, no new walks except four replays."""
import csv
import json
import math
from pathlib import Path
import numpy as np
from hops import graph, track
import transfer
from tail import Spectrum


def replay(case):
    """The first planned walk that was still inside the 16 nm film at the horizon."""
    first, walk0, law, temperature = transfer.CASES[case]
    with Path('transfer/walks.csv').open() as stream:
        w = next((r for r in csv.DictReader(stream) if r['case'] == case and not r['plane16_ns']), None)
    if w is None:
        return []
    e = transfer.energies(law, int(w['map_seed']))
    steps = track(graph(e, temperature), transfer.WIDTH, float(transfer.HORIZON), int(w['walk_seed']))
    name = {'cold': 'First unfinished walk at 270 K', 'laplace': 'First unfinished walk, Laplace disorder'}[case]
    return [dict(name=name, arm=f'{case} 16', map_seed=int(w['map_seed']), walk_seed=int(w['walk_seed']),
                 end_ns=float(transfer.HORIZON), collected=0,
                 plane10_ns=float(w['plane10_ns']) if w['plane10_ns'] else None,
                 energy_meV=np.round(1000*e, 1).tolist(),
                 map_model=Spectrum(e, temperature).survival(transfer.CHECKPOINTS).tolist(),
                 steps=[[round(s[0], 3), *s[2]] for s in steps])]


def data():
    long, new = [json.loads(Path(f'{d}/results.json').read_text()) for d in ('tail', 'transfer')]
    return dict(checkpoints=long['checkpoints']+new['checkpoints'],
                quantiles=long['quantiles']+[dict(q, map_weights='equal') for q in new['quantiles']],
                ratios=new['ratios'], curves=long['curves'] | new['curves'],
                replays=long['replays']+replay('cold')+replay('laplace'))


def links(page):
    """Point the shared template at both result folders."""
    for name in ('checkpoints', 'quantiles', 'contrasts', 'walks'):
        page = page.replace(f'href="{name}.csv"', f'href="../tail/{name}.csv"')
    new = ''.join(f'<a href="../transfer/{n}.csv" download>New conditions: {n}</a> · ' for n in ('checkpoints', 'quantiles', 'ratios', 'walks'))
    return page.replace('<!--LINKS-->', new+'<a href="../transfer-design.md">Design of the new conditions</a> · ')


def plain(ax):
    ax.spines[['top', 'right']].set_visible(False)


def stress(folder, d):
    """Walks under the new conditions, their own model, and the old condition on matched sites."""
    import matplotlib.pyplot as plt
    fig, axes = plt.subplots(1, 2, figsize=(9.4, 4.4), sharey=True, layout='constrained')
    t = np.array(d['curves']['time_ns'])
    for ax, case, title in zip(axes, transfer.CASES, ('Colder: 270 K, Gaussian', 'Heavier tails: 300 K, Laplace')):
        arm = f'{case} 16'
        c = d['curves'][arm]
        seen = t <= transfer.HORIZON
        ax.plot(t, 100*np.array(c['old']), color='#6a7780', lw=1.4, ls='--', label='300 K, Gaussian, matched sites')
        ax.plot(t[seen], 100*np.array(c['model'])[seen], color='#8b311f', lw=1.7, label='Model for these conditions')
        ax.plot(t[~seen], 100*np.array(c['model'])[~seen], color='#8b311f', lw=1.7, ls=':', label='Model beyond 5000 ns')
        rows = [r for r in d['checkpoints'] if r['arm'] == arm]
        x = [r['checkpoint_ns'] for r in rows]
        ax.errorbar(x, [50*(r['low']+r['high']) for r in rows], yerr=[50*(r['high']-r['low']) for r in rows],
                    fmt='none', ecolor='#7fb8a4', elinewidth=7, label='Simultaneous 99% band')
        ax.scatter(x, [100*r['observed'] for r in rows], color='#006954', s=22, zorder=3, label='4096 walks')
        ax.axhline(10, color='#87929e', lw=.8)
        ax.text(21, 11.5, '10% left', color='#355659', fontsize=9)
        q = next(r for r in d['quantiles'] if r['arm'] == arm and r['level'] == .9)
        walks = 'not reached by 5000 ns' if q['observed_ns'] is None else f"{q['observed_ns']:.0f} ns"
        ax.set_title(f"{title}\np90: model {q['model_ns']:.0f} ns, walks {walks}", loc='left', fontsize=10.5)
        ax.set(xscale='log', xlim=(20, 20000), ylim=(0, 103), xlabel='Time since injection (ns)')
        plain(ax)
    axes[0].set_ylabel('Still in the 16 nm film (%)')
    axes[1].legend(loc='upper right', frameon=False, fontsize=8.5)
    fig.savefig(folder/'transfer.png', dpi=170)
    plt.close(fig)


def mechanism(folder, d):
    """One simulated walk: the landscape, the time spent on each site and the progress of the clock."""
    import matplotlib.pyplot as plt
    r = d['replays'][0]
    e, s = np.array(r['energy_meV']), r['steps']
    start = np.array([x[0] for x in s]+[r['end_ns']])
    spent = np.zeros_like(e)
    for (_, x, y), wait in zip(s, np.diff(start)):
        spent[x, y] += wait
    fig, axes = plt.subplots(3, 1, figsize=(8.2, 7.4), layout='constrained', height_ratios=(1, 1, 1.15))
    top = axes[0].imshow(e.T, cmap='cividis', aspect='auto', origin='lower')
    fig.colorbar(top, ax=axes[0], label='Site energy (meV)')
    axes[0].set_title('a  A frozen energy landscape', loc='left', fontsize=11)
    low = axes[1].imshow(np.where(spent > 0, spent, np.nan).T, cmap='Oranges', aspect='auto', origin='lower')
    fig.colorbar(low, ax=axes[1], label='Time spent (ns)')
    x, y = np.unravel_index(spent.argmax(), spent.shape)
    share = 100*spent.max()/r['end_ns']
    axes[1].set_title(f'b  One walk spends {share:.0f}% of its time on a single site', loc='left', fontsize=11)
    for ax in axes[:2]:
        ax.plot(x, y, 's', ms=17, mfc='none', mec='#b3261e', mew=1.8)
        ax.set(ylabel='Row (nm)', xticks=range(0, 17, 2), yticks=(0, 4, 7))
    axes[2].step(start, [p[1] for p in s]+[16 if r['collected'] else s[-1][1]], where='post', color='#006954', lw=1.2)
    axes[2].axhline(16, color='#87929e', lw=.8, ls='--')
    axes[2].set(xlabel='Time since injection (ns)', ylabel='Plane (nm)', yticks=range(0, 17, 4))
    axes[2].set_title(f"c  Progress comes in bursts. {'Collected' if r['collected'] else 'Unfinished'} at {r['end_ns']:.0f} ns",
                      loc='left', fontsize=11)
    plain(axes[2])
    fig.savefig(folder/'trap.png', dpi=170)
    plt.close(fig)
    return dict(share=share, site=(int(x), int(y)), energy_meV=float(e[x, y]), hops=len(s), end_ns=r['end_ns'])


if __name__ == '__main__':
    d = data()
    raw = json.dumps(d, allow_nan=False, separators=(',', ':'))
    Path('demo').mkdir(exist_ok=True)
    Path('demo/index.html').write_text(links(Path('tail.in').read_text()).replace('/*DATA*/null', raw))
    folder = Path('figures')
    folder.mkdir(exist_ok=True)
    stress(folder, d)
    print(mechanism(folder, d))
