"""Draw the figures of the report and the calm figures of the article (aNN) from the saved results.

Run from the repository root: python report/figures.py

Two calculations were made for this report and are marked so in data/DATA.md: the 90th percentile of every
single film, and the deepest site of every single film. Both use the study's own model.
"""
import csv
import json
import math
import sys
from pathlib import Path
import numpy as np
sys.path[:0] = [str(Path(__file__).resolve().parents[1])]
from plotstyle import FAINT, INK, MARK, MODEL, RUN, SOFT, figure, table
import hand
from hand import GREY, PALE, calm, note, pointer, sheet, words
import longrun
import swap
import transfer
from matplotlib.colors import LogNorm
from matplotlib.patches import Rectangle
from hops import graph, track
from tail import Spectrum, time_quantile

LONG, NEW = [json.loads(Path(f'{d}/results.json').read_text()) for d in ('tail', 'transfer')]
FILMS = {'coupled 16': 'Gaussian, 300 K', 'cold 16': 'Gaussian, 270 K', 'laplace 16': 'Laplace, 300 K'}


def rows(name):
    with Path(name).open() as stream:
        return list(csv.DictReader(stream))


def quantile(arm, level):
    return next(q for q in LONG['quantiles']+NEW['quantiles']
                if q['arm'] == arm and q['level'] == level and q.get('map_weights', 'equal') == 'equal')


def save(fig, name):
    """In the report charts a white patch lies under every label, so that no grid line runs through words."""
    if not name.startswith('a'):
        for ax in fig.axes:
            for text in ax.texts:
                text.set_bbox(dict(fc='white', ec='none', pad=.8))
    hand.save(fig, name)


def energies_of(law):
    return [transfer.energies(law, 520000+i) for i in range(transfer.MAPS)]


def late_curves():
    """Share inside against time for the 16 nm Laplace films and their Gaussian partners, out to 60,000 ns.
    The saved curves stop near 22,000 ns, so the study's model is evaluated again on a longer grid."""
    t = np.geomspace(30, 6e4, 240)
    out = [t]
    for law in ('laplace', 'gaussian'):
        maps = [Spectrum(e, 300.) for e in energies_of(law)]
        out.append(np.array([100*np.mean([m.survival(x) for m in maps]) for x in t]))
    return out


def two_laws():
    """Equal spread, different tails."""
    x = np.linspace(-450, 450, 901)
    gauss, b = np.exp(-x**2/2/70**2)/70/math.sqrt(2*math.pi), 70/math.sqrt(2)
    laplace = np.exp(-abs(x)/b)/2/b
    fig, (a, c) = figure(9.4, 4.1, cols=2)
    for ax in (a, c):
        ax.plot(x, 1000*gauss, color=SOFT)
        ax.plot(x, 1000*laplace, color=RUN)
        ax.set(xlabel='Site energy (meV)')
    a.set(ylabel='Probability per meV (‰)', title='Same mean, same spread', ylim=(0, 11.5))
    a.annotate('Gaussian', (90, 3.6), color=SOFT)
    a.annotate('Laplace', (-170, 2.2), color=RUN, ha='right')
    c.set(yscale='log', ylim=(1e-4, 1500), title='The far tails differ')
    c.axvspan(-450, -210, color=MARK, alpha=.1, lw=0)
    c.annotate('deep: below −210 meV', (-440, 2.5e-4), color=MARK, fontsize=10)
    note(a, 'more sites close\nto the mean', (.8, .86), (8, 9.2), RUN, bend=.15)
    note(c, 'very deep sites are\n5.3 times as common', (.4, .89), (-300, 1000*float(np.exp(-300/b)/2/b)), MARK, bend=.2)
    save(fig, '04-two-laws')
    table('04-two-laws', [dict(energy_meV=round(float(e), 1), gaussian_per_meV=float(g), laplace_per_meV=float(p)) for e, g, p in zip(x, gauss, laplace)])
    fig, ax = calm(7.0, 3.3)
    ax.axvspan(-450, -210, color=PALE, alpha=.45, lw=0)
    ax.plot(x, 1000*gauss, color=GREY, lw=1.4)
    ax.plot(x, 1000*laplace, color=MODEL, lw=1.4)
    ax.set(yscale='log', ylim=(1e-4, 20), xlim=(-450, 450), xlabel='Site energy (meV)', ylabel='Probability per meV (‰)')
    ax.set_yticks([.001, .1, 10], ['0.001', '0.1', '10'])
    ax.minorticks_off()
    ax.text(-440, 6, 'deep sites', color=INK, fontsize=10)
    ax.text(268, 2.0e-1, 'Laplace', color=MODEL, fontsize=10.5)
    ax.text(160, 1.6e-3, 'Gaussian', color=GREY, fontsize=10.5, ha='right')
    save(fig, 'a04-two-laws')


def one_walk():
    """Where the first unfinished Laplace walk spent its time."""
    w = next(r for r in rows('transfer/walks.csv') if r['case'] == 'laplace' and not r['plane16_ns'])
    e = transfer.energies('laplace', int(w['map_seed']))
    steps = track(graph(e, 300.), 8, 5000., int(w['walk_seed']))
    stay = np.zeros(e.shape)
    for start, end, site, _ in steps:
        stay[site] += end-start
    fig, axes = figure(9.4, 6.0, rows=2, sharex=True)
    for ax, z, name, title, top in ((axes[0], 1000*e.T, 'RdBu_r', 'The ground: site energies (meV)', 250), (axes[1], np.where(stay.T > 0, stay.T, np.nan), 'Blues', 'The walk: time spent on each site (ns)', None)):
        im = ax.imshow(z, aspect='auto', cmap=name, **(dict(vmin=-top, vmax=top) if top else dict(norm=LogNorm(1, stay.max()))))
        fig.colorbar(im, ax=ax, pad=.01)
        ax.set(title=title, ylabel='Row')
        ax.grid(False)
    x, y = np.unravel_index(stay.argmax(), stay.shape)
    for ax in axes:
        ax.add_patch(Rectangle((x-.5, y-.5), 1, 1, fill=False, ec=MARK, lw=2.5))
    axes[1].set_xlabel('Plane, 0 is the entrance and 16 the exit')
    note(axes[1], f'stuck here: −{-1000*e[x, y]:.0f} meV,\n{stay[x, y]:,.0f} of 5,000 ns', (.46, .56), (x, y-.6), MARK, size=13.5, bend=-.3, start=(.66, .56))
    save(fig, '06-one-walk')
    table('06-one-walk', [dict(plane=i, row=j, energy_meV=round(1000*float(e[i, j]), 3), time_ns=round(float(stay[i, j]), 3)) for i, j in np.ndindex(e.shape)])


def survival():
    """The main result."""
    t = np.array(NEW['curves']['time_ns'])
    fig, axes = figure(9.4, 4.9, cols=2, sharey=True)
    out = []
    for ax, arm, title in zip(axes, ('cold 16', 'laplace 16'), ('Colder film, 270 K', 'Heavier tails, 300 K')):
        c, seen = NEW['curves'][arm], t <= 5000
        old, model = 100*np.array(c['old']), 100*np.array(c['model'])
        ax.plot(t, old, color=SOFT, lw=1.5, ls='--')
        ax.plot(t[seen], model[seen], color=MODEL)
        ax.plot(t[~seen], model[~seen], color=MODEL, ls=':')
        for tt, o, m in zip(t, old, model):
            out.append(dict(film=FILMS[arm], kind='curve', time_ns=float(tt), walks='', walks_inside_pct='', model_pct=float(m), band_low_pct='', band_high_pct='', gaussian_300K_model_pct=float(o)))
        for r in (r for r in NEW['checkpoints'] if r['arm'] == arm):
            ax.plot([r['checkpoint_ns']]*2, [100*r['low'], 100*r['high']], color=RUN, lw=9, alpha=.3, solid_capstyle='butt')
            ax.plot(r['checkpoint_ns'], 100*r['observed'], 'o', color=RUN)
            out.append(dict(film=FILMS[arm], kind='walks', time_ns=r['checkpoint_ns'], walks=r['walks'], walks_inside_pct=100*r['observed'], model_pct=100*r['model'], band_low_pct=100*r['low'], band_high_pct=100*r['high'], gaussian_300K_model_pct=100*r['old_condition']))
        ax.axvline(5000, color=SOFT, lw=1)
        ax.axhline(10, color=MARK, lw=1)
        ax.set(xscale='log', xlim=(20, 2.2e4), ylim=(0, 108), title=title, xlabel='Time since the carriers entered (ns)')
        ax.text(5500, 101, 'walks end', color=SOFT, fontsize=10)
        ax.text(22, 12.5, '10% still inside', color=MARK, fontsize=10)
    axes[0].set_ylabel('Carriers still inside (%)')
    axes[1].plot([], [], 'o', color=RUN, label='4,096 walks, with their 99% band')
    axes[1].plot([], [], color=MODEL, label='model for the same films')
    axes[1].plot([], [], color=MODEL, ls=':', label='model, nothing followed this far')
    axes[1].plot([], [], color=SOFT, ls='--', label='same sites, Gaussian at 300 K')
    fig.legend(*axes[1].get_legend_handles_labels(), loc='outside lower center', ncol=2, fontsize=10)
    note(axes[0], 'five times fixed in advance,\nevery point on the curve', (.29, .24), (1000, 57.7), RUN, bend=-.2)
    note(axes[1], 'past here\nmodel\nonly', (.905, .48), (10000, float(np.interp(10000, t, 100*np.array(NEW['curves']['laplace 16']['model'])))), MODEL, bend=.15)
    save(fig, '08-survival')
    table('08-survival', out)

    long_t, heavy, plain = late_curves()
    fig, ax = calm(7.2, 3.9)
    seen = long_t <= 5000
    ax.plot(long_t, plain, color=GREY, lw=1.4)
    ax.plot(long_t[seen], heavy[seen], color=MODEL, lw=1.7)
    ax.plot(long_t[~seen], heavy[~seen], color=MODEL, lw=1.7, ls=(0, (1, 2)))
    for r in (r for r in NEW['checkpoints'] if r['arm'] == 'laplace 16'):
        ax.plot(r['checkpoint_ns'], 100*r['observed'], 'o', color=INK, ms=4.5, zorder=5)
    ax.plot([30, 6e4], [10, 10], color=INK, lw=.6)
    for v in (NEW_Q('laplace 16', 'gaussian'), NEW_Q('laplace 16', 'laplace')):
        ax.plot([v, v], [0, 10], color=INK, lw=.6)
        ax.plot(v, 10, 'o', mfc='white', mec=INK, ms=5, zorder=6)
    ax.axvline(5000, color=PALE, lw=1, zorder=0)
    ax.set(xscale='log', xlim=(30, 6e4), ylim=(0, 104), xlabel='Time since the carriers entered (ns)', ylabel='Carriers still inside (%)')
    ax.set_xticks([100, 1000, 10000], ['100', '1,000', '10,000'])
    ax.set_yticks([0, 10, 50, 100])
    ax.text(5300, 101, 'walks end', color=GREY, fontsize=9.5)
    ax.text(33, 13, 'a tenth remains', color=INK, fontsize=9.5)
    ax.text(3000, 4, '3,354 ns', color=INK, fontsize=10, ha='right')
    ax.text(27000, 16, '28,657 ns', color=INK, fontsize=10)
    ax.text(230, 36, 'Gaussian disorder', color=GREY, fontsize=10.5, ha='right')
    ax.text(5900, 45, 'Laplace disorder, model', color=MODEL, fontsize=10.5)
    ax.text(5900, 38, 'dots: 4,096 walks', color=INK, fontsize=9.5)
    save(fig, 'a08-survival')


def NEW_Q(arm, law):
    r = next(r for r in rows('transfer/ratios.csv') if r['arm'] == arm and r['level'] == '0.9')
    return float(r['gaussian_300K_same_sites_ns' if law == 'gaussian' else 'new_ns'])


def twenty():
    """All twenty comparisons, and the control that must fail."""
    c = NEW['checkpoints']
    fig, axes = figure(9.0, 6.0, cols=2, sharey=True)
    for ax, key, title, colour in ((axes[0], 'model', 'Right model: 20 of 20 inside', RUN), (axes[1], 'old_condition', 'Wrong model: 20 of 20 outside', MODEL)):
        for i, r in enumerate(c):
            ax.plot([100*(r['low']-r['model']), 100*(r['high']-r['model'])], [i, i], color=SOFT, lw=7, alpha=.3, solid_capstyle='butt')
            ax.plot(100*(r['observed']-r[key]), i, 'o', color=colour)
        ax.axvline(0, color=INK, lw=1)
        ax.set(title=title, xlabel='Walks minus model (percentage points)')
    axes[0].set(yticks=range(20), yticklabels=[f"{FILMS[r['arm'].split()[0]+' 16']}, {r['length_nm']} nm, {r['checkpoint_ns']:,} ns" for r in c], ylim=(19.8, -3.4), xlim=(-5, 5))
    axes[1].set_xlim(-4, 23)
    axes[0].tick_params(axis='y', labelsize=9.5)
    note(axes[0], 'grey bar: the allowed gap', (.25, .93), (-1.9, -.2), SOFT, bend=.3)
    note(axes[1], 'the control had to fail', (.55, .93), (13.6, 0), MODEL, bend=-.3)
    save(fig, '09-twenty-comparisons')
    table('09-twenty-comparisons', [dict(film=FILMS[r['arm'].split()[0]+' 16'], thickness_nm=r['length_nm'], time_ns=r['checkpoint_ns'], walks_minus_model_points=100*(r['observed']-r['model']), band_low_points=100*(r['low']-r['model']), band_high_points=100*(r['high']-r['model']), walks_minus_wrong_model_points=100*(r['observed']-r['old_condition'])) for r in c])


def median_and_tail():
    """The median hides what the slowest tenth shows."""
    fig, ax = figure(9.0, 4.6)
    out = []
    for i, (arm, name) in enumerate(FILMS.items()):
        a, b = [quantile(arm, q) for q in (.5, .9)]
        ax.plot([a['model_ns'], b['model_ns']], [i, i], color=FAINT, lw=6, zorder=0)
        for q, m in ((a, 's'), (b, 'D')):
            ax.plot([q['model_map_low_ns'], q['model_map_high_ns']], [i, i], color=MODEL, lw=1.4)
            ax.plot(q['model_ns'], i, m, color=MODEL, ms=9)
            ax.annotate(f"{q['model_ns']:,.0f}", (q['model_ns'], i), xytext=(0, 11), textcoords='offset points', ha='center')
            if q['observed_ns']:
                ax.plot(q['observed_ns'], i+.2, 'o', color=RUN, ms=6)
            out.append(dict(film=name, thickness_nm=16, level=q['level'], model_ns=q['model_ns'], model_low_ns=q['model_map_low_ns'], model_high_ns=q['model_map_high_ns'], walks_ns=q['observed_ns']))
    ax.axvline(5000, color=SOFT, lw=1)
    ax.text(5250, 3.0, 'walks end', color=SOFT, fontsize=10)
    ax.set(xscale='log', yticks=range(3), yticklabels=FILMS.values(), ylim=(3.15, -.75), xlim=(450, 6.5e4), xlabel='Time (ns)', title='Two medians nearly agree, the slowest tenths do not')
    ax.set_xticks([500, 1000, 3000, 10000, 30000, 60000], ['500', '1,000', '3,000', '10,000', '30,000', '60,000'])
    ax.minorticks_off()
    for m, c, n in (('s', MODEL, 'half out, model'), ('D', MODEL, '90% out, model'), ('o', RUN, 'walks, where reached')):
        ax.plot([], [], m, color=c, label=n)
    fig.legend(loc='outside lower center', ncol=3, fontsize=10)
    note(ax, 'nearly the same middle', (.45, .415), (1850, 1.9), INK, bend=.15)
    note(ax, 'and 3.8 times apart\nat the end', (.83, .5), (20000, 1.93), MODEL, bend=-.2)
    save(fig, '10-median-and-tail')
    table('10-median-and-tail', out)
    fig, ax = calm(7.2, 2.9)
    for i, (arm, name) in enumerate(FILMS.items()):
        a, b = [quantile(arm, q)['model_ns'] for q in (.5, .9)]
        colour = MODEL if arm == 'laplace 16' else INK
        ax.plot([a, b], [i, i], color=PALE, lw=1.2, zorder=0)
        ax.plot(a, i, 'o', color=GREY, ms=6)
        ax.plot(b, i, 'o', color=colour, ms=8)
        ax.text(a, i-.27, f'{a:,.0f}', ha='center', fontsize=10, color=GREY)
        ax.text(b, i-.27, f'{b:,.0f}', ha='center', fontsize=10, color=colour)
    ax.set(xscale='log', yticks=range(3), yticklabels=FILMS.values(), ylim=(2.45, -.8), xlim=(450, 5e4), xlabel='Model time (ns)')
    ax.set_xticks([1000, 10000], ['1,000', '10,000'])
    ax.minorticks_off()
    ax.spines['left'].set_visible(False)
    ax.tick_params(axis='y', length=0)
    ax.text(699, -.7, 'half are out', ha='center', fontsize=9.5, color=GREY)
    ax.text(2992, -.7, '90% are out', ha='center', fontsize=9.5, color=INK)
    save(fig, 'a10-median-and-tail')


def ratios():
    """How far the answer moves with other films of the same law."""
    fig, ax = figure(9.0, 3.9)
    out = []
    for i, r in enumerate(x for x in NEW['ratios'] if x['level'] == .9):
        ax.plot([r['low'], r['high']], [i, i], color=MODEL, lw=2)
        ax.plot(r['ratio'], i, 'D', color=MODEL, ms=9)
        ax.annotate(f"{r['ratio']:.1f}", (r['ratio'], i), xytext=(0, 10), textcoords='offset points', ha='center')
        out.append(dict(film=r['arm'], ratio_p90=r['ratio'], low=r['low'], high=r['high']))
    ax.axvline(1, color=INK, lw=1)
    ax.set(xscale='log', xlim=(.9, 16), yticks=range(4), yticklabels=['270 K, 10 nm', '270 K, 16 nm', 'Laplace, 10 nm', 'Laplace, 16 nm'], ylim=(3.5, -.6), xlabel='90% mark relative to the same sites at 300 K, Gaussian', title='Every change slows the last tenth, heavy tails most')
    ax.set_xticks([1, 2, 5, 10, 15], ['1', '2', '5', '10', '15'])
    ax.minorticks_off()
    note(ax, 'cooling by 30 K:\nabout twice, tightly', (.6, .84), (2.25, 0), INK, bend=.1)
    note(ax, 'heavy tails: larger,\nand less certain', (.73, .6), (7.2, 1.95), MODEL, bend=-.2)
    save(fig, '11-ratios')
    table('11-ratios', out)


def early():
    """The heavy-tailed film is ahead at first."""
    c = NEW['curves']['laplace 16']
    t = np.array(NEW['curves']['time_ns'])
    gap = 100*(np.array(c['model'])-np.array(c['old']))
    keep = t >= 20
    fig, ax = figure(9.0, 3.9)
    ax.plot(t[keep], gap[keep], color=MODEL)
    ax.axhline(0, color=INK, lw=1)
    ax.axvline(340, color=MARK, lw=1)
    ax.set(xscale='log', xlim=(20, 2.2e4), ylim=(-7, 26), xlabel='Time since the carriers entered (ns)', ylabel='Laplace minus Gaussian (percentage points)', title='First ahead, then far behind')
    ax.set_xticks([30, 100, 340, 1000, 3000, 10000], ['30', '100', '340', '1,000', '3,000', '10,000'])
    ax.minorticks_off()
    note(ax, 'below zero: fewer carriers left\nin the heavy-tailed film', (.22, .5), (170, -2.1), RUN if False else INK, bend=.15)
    note(ax, 'above zero: more carriers\nstill held', (.74, .5), (4500, 19.8), MODEL, bend=.15)
    save(fig, '12-early-lead')
    table('12-early-lead', [dict(time_ns=float(a), laplace_minus_gaussian_points=float(b)) for a, b in zip(t[keep], gap[keep])])


def exchange():
    """The cause, by intervention."""
    r = [x for x in rows('transfer/swap.csv') if x['length_nm'] == '16']
    names = ['Gaussian films', 'Gaussian films\ngiven the deep sites', 'Laplace films with the\ndeep sites levelled', 'Laplace films']
    fig, ax = figure(9.0, 4.4)
    for i, (x, n) in enumerate(zip(r, names)):
        v, half = float(x['p90_model_ns']), float(x['p50_model_ns'])
        deep = i in (1, 3)
        ax.plot([half, v], [i, i], color=MARK if deep else SOFT, lw=2)
        ax.plot(half, i, 's', color=MARK if deep else SOFT, ms=7)
        ax.plot(v, i, 'D', color=MARK if deep else SOFT, ms=10)
        ax.annotate(f'{v:,.0f} ns', (v, i), xytext=(12, 0), textcoords='offset points', va='center')
    ax.set(xscale='log', xlim=(500, 2.2e5), yticks=range(4), yticklabels=names, ylim=(3.6, -.6), xlabel='Model time until half (square) and 90% (diamond) are out (ns)', title='About one site per film decides the slowest tenth')
    ax.set_xticks([1000, 3000, 10000, 30000, 100000], ['1,000', '3,000', '10,000', '30,000', '100,000'])
    ax.minorticks_off()
    note(ax, 'put them in', (.84, .86), (50000, .8), MARK, bend=.2)
    note(ax, 'take them out', (.76, .37), (9000, 2), INK, bend=-.15)
    save(fig, '14-exchange')
    table('14-exchange', [dict(films=n.replace('\n', ' '), median_model_ns=float(x['p50_model_ns']), p90_model_ns=float(x['p90_model_ns'])) for x, n in zip(r, names)])
    fig, ax = calm(7.2, 2.9)
    labels = ['Gaussian', 'Gaussian, deep sites put in', 'Laplace, deep sites levelled', 'Laplace']
    for i, x in enumerate(r):
        v = float(x['p90_model_ns'])
        colour = MODEL if i in (1, 3) else GREY
        ax.plot([1000, v], [i, i], color=PALE, lw=1, zorder=0)
        ax.plot(v, i, 'o', color=colour, ms=9)
        ax.text(v*1.14, i, f'{v:,.0f} ns', va='center', fontsize=10, color=INK)
    ax.set(xscale='log', xlim=(1000, 1e5), yticks=range(4), yticklabels=labels, ylim=(3.5, -.5), xlabel='Time until 90% are out (ns)')
    ax.set_xticks([1000, 10000, 100000], ['1,000', '10,000', '100,000'])
    ax.minorticks_off()
    ax.spines['left'].set_visible(False)
    ax.tick_params(axis='y', length=0)
    save(fig, 'a14-exchange')


def single_films():
    """Made for this report: each film's own 90th percentile and its deepest site."""
    out = []
    for i in range(transfer.MAPS):
        seed = transfer.CASES['laplace'][0]+i
        for law in ('gaussian', 'laplace'):
            e = transfer.energies(law, seed)
            out.append(dict(landscape=i, law=law, deepest_site_meV=1000*float(e[:-1].min()), own_p90_ns=float(time_quantile([Spectrum(e, 300.)], .9))))
    table('15-single-films', out)
    fig, ax = figure(9.0, 4.8)
    for law, colour in (('gaussian', SOFT), ('laplace', RUN)):
        p = [r for r in out if r['law'] == law]
        ax.plot([-r['deepest_site_meV'] for r in p], [r['own_p90_ns'] for r in p], 'o', color=colour, ms=6, alpha=.65, mec='white', label=law.capitalize())
    d = np.linspace(130, 480, 60)
    k, tilt = 8.617333262145e-5*300, .020
    ax.plot(d, np.exp(d/1000/k)/(math.exp(tilt/k)+2+math.exp(-tilt/k)), color=MODEL, ls='--', label='mean wait on one isolated site of that depth')
    ax.axvline(210, color=MARK, lw=1)
    ax.text(213, 40, 'deep', color=MARK)
    ax.set(yscale='log', xlabel='Depth of the deepest site (meV)', ylabel='Time until 90% are out of that film (ns)', title='The deeper its deepest site, the slower the film')
    ax.legend(loc='lower right', fontsize=10)
    note(ax, 'above the line: a carrier can\ncome back to the same hole', (.5, .85), (300, 4.5e5), INK, bend=-.15)
    save(fig, '15-single-films')


def window():
    """What a shorter observation can say."""
    ten = np.sort([float(r['plane10_ns'] or 'inf') for r in rows('transfer/walks.csv') if r['case'] == 'cold'])
    assert ten.size == 4096
    horizon = np.geomspace(300, 5000, 60)
    out = []
    true = quantile('cold 10', .9)['model_ns']
    honest = float(np.quantile(ten, .9, method='inverted_cdf'))
    for h in horizon:
        cut = float(np.quantile(ten[ten <= h], .9, method='inverted_cdf'))
        out.append(dict(followed_until_ns=float(h), dropping_unfinished_ns=cut, calling_them_finished_ns=float(min(h, honest)), counting_them_ns=honest if honest <= h else ''))
    seen = [r for r in out if r['counting_them_ns']]
    table('16-window', out)
    drop = [r['dropping_unfinished_ns'] for r in out]
    fig, ax = figure(9.0, 4.6)
    ax.plot(horizon, drop, color=MODEL)
    ax.plot([r['followed_until_ns'] for r in seen], [r['counting_them_ns'] for r in seen], color=RUN, lw=4)
    ax.axhline(true, color=SOFT, ls='--', lw=1.3)
    ax.text(310, true*1.06, f'model for these films, {true:,.0f} ns', color=SOFT)
    ax.set(xscale='log', yscale='log', xlim=(300, 5300), ylim=(150, 7500), xlabel='How long the walks were followed (ns)', ylabel='Reported time until 90% are out (ns)', title='Throwing away unfinished walks gives an answer, a wrong one')
    for axis in (ax.xaxis, ax.yaxis):
        axis.set_major_formatter(lambda v, _: f'{v:,.0f}')
        axis.set_minor_formatter(lambda v, _: '')
    ax.set_xticks([300, 500, 1000, 2000, 5000])
    ax.set_yticks([200, 500, 1000, 2000, 5000])
    note(ax, 'unfinished walks thrown away:\nalways a number, always too low', (.66, .16), (1500, float(np.interp(1500, horizon, drop))), MODEL, bend=-.2)
    note(ax, 'counted: no answer until late,\nthen the right one', (.5, .7), (4400, honest*.96), RUN, bend=-.2)
    save(fig, '16-window')
    fig, ax = calm(7.2, 3.3)
    ax.plot(horizon, drop, color=MODEL, lw=1.6)
    ax.plot([r['followed_until_ns'] for r in seen], [r['counting_them_ns'] for r in seen], color=INK, lw=2.6)
    ax.axhline(true, color=GREY, lw=.8, ls=(0, (4, 3)))
    ax.set(xscale='log', xlim=(300, 5200), ylim=(0, 4700), xlabel='How long the walks were followed (ns)', ylabel='Reported 90% mark (ns)')
    ax.set_xticks([300, 1000, 5000], ['300', '1,000', '5,000'])
    ax.minorticks_off()
    ax.set_yticks([0, 2000, 4000], ['0', '2,000', '4,000'])
    ax.text(310, true+130, 'model for these films', color=GREY, fontsize=10)
    ax.text(3900, 3500, 'unfinished walks counted', color=INK, fontsize=10, ha='right')
    ax.text(900, 1500, 'unfinished walks dropped', color=MODEL, fontsize=10, ha='right')
    save(fig, 'a16-window')


def band_power():
    """How wrong a rate would have to be before the band of the first test noticed."""
    data = rows('tail/sensitivity.csv')
    names = list(dict.fromkeys(r['walks_follow'] for r in data))
    fig, ax = figure(9.0, 4.4)
    out = []
    for length, shift, colour in (('10', -.19, SOFT), ('16', .19, RUN)):
        v = [100*float(next(r for r in data if r['walks_follow'] == n and r['length_nm'] == length)['flagged']) for n in names]
        ax.barh(np.arange(len(names))+shift, v, height=.36, color=colour, label=f'{length} nm')
        for i, x in enumerate(v):
            ax.text(x+1, i+shift, f'{x:.0f}%' if x >= 1 else 'under 1%', va='center', fontsize=9.5)
            out.append(dict(walks_follow=names[i], length_nm=int(length), repeats_flagged_pct=x))
    ax.set(yticks=range(len(names)), yticklabels=names, ylim=(len(names)-.4, -.6), xlim=(0, 115), xlabel='Repeats in which the band raised a flag (%)', title='A small error can slip through the band')
    ax.grid(axis='y', visible=False)
    ax.legend(loc='upper right', fontsize=10, bbox_to_anchor=(1.0, 1.02))
    note(ax, 'a field 5% too low is\nmore often missed at 10 nm', (.53, .905), (35, .8), MODEL, bend=-.15)
    save(fig, '17-band-power')
    table('17-band-power', out)


def box(ax, x, y, w, h, text='', color=INK, ec=GREY, size=9.5):
    ax.add_patch(Rectangle((x, y), w, h, fill=False, ec=ec, lw=.8))
    if text:
        words(ax, x+w/2, y+h/2, text, size, color)


def diagrams():
    """The two precise diagrams of the article: the film and the test."""
    fig, ax = sheet(7.2, 3.0)
    e = [0, .6, -.5, .9, .2, -7.2, -.3, .7, -.8, .4, .1]
    pts = [(6+6*i, 21-.75*i+1.6*v*(1 if v > -5 else .9)) for i, v in enumerate(e)]
    ax.plot([6, 66], [21, 21-.75*10], color=PALE, lw=.9, ls=(0, (4, 3)), zorder=0)
    for i, (x, y) in enumerate(pts):
        ax.plot([x-2.2, x+2.2], [y, y], color=MODEL if i == 5 else INK, lw=1.6 if i == 5 else 1.1)
    ax.plot(pts[1][0], pts[1][1]+1.2, 'o', color=INK, ms=6)
    pointer(ax, (pts[1][0]+.8, pts[1][1]+2.4), (pts[2][0]-.8, pts[2][1]+2.0))
    words(ax, 16, 26.5, 'downhill: about one hop per ns', 9.5)
    ax.plot(pts[5][0], pts[5][1]+1.2, 'o', color=MODEL, ms=6)
    pointer(ax, (pts[5][0]+1.4, pts[5][1]+2), (pts[6][0]-1.6, pts[6][1]-1), MODEL)
    words(ax, 41.5, 10, 'uphill: rare', 9.5, MODEL, ha='left')
    words(ax, pts[5][0], pts[5][1]-2.6, 'one very deep site', 10, MODEL)
    ax.plot([69, 69], [7, 22], color=INK, lw=1.4)
    words(ax, 69, 24.5, 'exit', 10)
    words(ax, 6, 18, 'entrance', 10)
    words(ax, 57, 20, 'the field tilts the ground', 9.5, GREY)
    save(fig, 'a02-idea')

    fig, ax = sheet(7.2, 3.1)
    words(ax, 9, 17, 'one set of\nrandom energies\nand hop rates', 10)
    for y, c, a, b in ((24, INK, '4,096 random walks', 'followed for 5,000 ns'), (10, MODEL, 'the model', 'no random numbers')):
        box(ax, 23, y-4, 21, 8, ec=c)
        words(ax, 33.5, y+1.3, a, 10, c)
        words(ax, 33.5, y-1.7, b, 9, GREY)
        pointer(ax, (16.5, 17), (22.6, y), GREY)
        pointer(ax, (44.4, y), (51, 17), GREY)
    words(ax, 57, 19, 'compared at\nfive fixed times', 10)
    words(ax, 57, 14, 'gap allowed: a 99% band', 9, GREY)
    pointer(ax, (63.5, 17), (66.5, 17), INK)
    words(ax, 69, 17, 'pass', 12, INK)
    words(ax, 33.5, 2.2, 'a third solver, written apart, repeats the model', 9, GREY)
    ax.plot([33.5, 33.5], [3.8, 5.8], color=GREY, lw=.8)
    save(fig, 'a07-test')


if __name__ == '__main__':
    for draw in (two_laws, one_walk, survival, twenty, median_and_tail, ratios, early, exchange, single_films, window, band_power, diagrams):
        draw()
