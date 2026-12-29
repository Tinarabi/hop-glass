"""Collect every number quoted in the documents, from the saved results. Run from the repository root: python report/quoted.py [--check]"""
import csv
import json
import math
import sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import swap
import transfer


def rows(name):
    with Path(name).open() as stream:
        return list(csv.DictReader(stream))


N = {}


def add(key, text, what, file):
    N[key] = dict(text=text, what=what, file=file)


def ns(value):
    return f'{float(value):,.0f}'


Q = {(r['arm'], r['level']): r for r in rows('transfer/quantiles.csv')}
R = {(r['arm'], r['level']): r for r in rows('transfer/ratios.csv')}
C = rows('transfer/checkpoints.csv')
S = [r for r in rows('transfer/swap.csv') if r['length_nm'] == '16']
T = {(r['arm'], r['level']): r for r in rows('tail/quantiles.csv') if r['map_weights'] == 'equal'}
F = rows('report/data/15-single-films.csv')
W = rows('report/data/16-window.csv')
quant, ratio, check, exchange = 'transfer/quantiles.csv', 'transfer/ratios.csv', 'transfer/checkpoints.csv', 'transfer/swap.csv'

for arm in ('cold 10', 'cold 16', 'laplace 10', 'laplace 16'):
    for level, word in (('0.5', 'median'), ('0.9', '90th percentile')):
        q, r = Q[arm, level], R[arm, level]
        add(f'{arm} {word}', ns(q['model_ns']), f'model {word}, {arm} nm, ns', quant)
        add(f'{arm} {word} walks', ns(q['observed_ns']) if q['observed_ns'] else 'not reached', f'{word} of the walks, {arm} nm, ns', quant)
        add(f'{arm} {word} range', f"{ns(q['model_map_low_ns'])} to {ns(q['model_map_high_ns'])}", f'95% interval of the model {word} when films are redrawn, ns', quant)
        add(f'{arm} {word} own', ns(q['mean_of_map_quantiles_ns']), f'mean of the single films\' {word}, model, ns', quant)
        add(f'{arm} {word} ratio', f"{float(r['ratio']):.2f} or {float(r['ratio']):.1f}, {float(r['low']):.1f} to {float(r['high']):.1f}, {float(r['low']):.2f} to {float(r['high']):.2f}", f'model {word} relative to the same sites at 300 K with Gaussian disorder, with 95% interval', ratio)
        add(f'{arm} {word} partner', ns(r['gaussian_300K_same_sites_ns']), f'model {word} of the matched Gaussian films at 300 K, ns', ratio)
add('micro', f"{float(S[0]['p90_model_ns'])/1000:.1f} and {float(Q['laplace 16', '0.9']['model_ns'])/1000:.0f}", 'the two model 90th percentiles in microseconds', exchange)
add('micro range', f"{float(Q['laplace 16', '0.9']['model_map_low_ns'])/1000:.0f} to {float(Q['laplace 16', '0.9']['model_map_high_ns'])/1000:.0f}", 'interval of the Laplace value in microseconds', quant)
add('spread of tails', f"{float(Q['laplace 16', '0.9']['model_ns'])/float(Q['cold 16', '0.9']['model_ns']):.1f}", 'Laplace over 270 K, model 90th percentile, 16 nm', quant)
for r in C:
    if r['checkpoint_ns'] == '5000':
        add(f"{r['arm']} left", f"{100*float(r['observed']):.1f}", f"percent of walks inside at 5,000 ns, {r['arm']} nm", check)
inside = sum(r['outside'] == '0' for r in C)
wrong = sum(r['outside_old_condition'] == '1' for r in C)
assert (inside, wrong, len(C)) == (20, 20, 20)
gap = [100*(float(r['observed'])-float(r['model'])) for r in C]
far = [100*(float(r['observed'])-float(r['old_condition'])) for r in C]
add('inside', '20 of 20', 'comparisons inside the band', check)
add('largest gap', f'{max(map(abs, gap)):.1f}', 'largest difference between walks and model, percentage points', check)
add('control gap', f'{min(far):.1f} to {max(far):.1f} or {min(far):.1f} to {max(far):.0f}', 'walks minus the wrong model, percentage points', check)
for r, key in zip(S, ('plain', 'given', 'levelled', 'heavy')):
    add(f'exchange {key}', f"{ns(r['p90_model_ns'])}, {ns(r['p50_model_ns'])}", f"model 90th percentile and median, 16 nm, {r['landscape']}, ns", exchange)
deep = float(np.mean([swap.swapped(520000+i)[1] for i in range(transfer.MAPS)]))
add('deep', f'{deep:.1f}, 1 in {round(128/deep, -1):.0f}', 'deep sites per 16 nm film, and their share', 'swap.py')
b = 70/math.sqrt(2)
share = [100*.5*math.erfc(3/math.sqrt(2)), 100*.5*math.exp(-210/b)]
add('share', f'{share[0]:.2f} and {share[1]:.2f}, {share[1]/share[0]:.1f} times', 'percent of sites below −210 meV under the two laws', 'transfer.py')
k = 8.617333262145e-5*300
wait = math.exp(.21/k)/(math.exp(.02/k)+2+math.exp(-.02/k))
add('wait', f'{wait:.0f} or {round(wait, -1):.0f}', 'mean wait on an isolated site 210 meV deep at 300 K, ns', 'methods.md')
add('kT', '25.9', 'thermal energy at 300 K, meV', 'methods.md')
add('ten', f'{math.log(10)*1000*k:.0f}', 'extra climb that makes a hop ten times rarer at 300 K, meV', 'methods.md')
for law in ('gaussian', 'laplace'):
    p = sorted(float(r['own_p90_ns']) for r in F if r['law'] == law)
    add(f'films {law}', f'{sum(p)/len(p):,.0f}, {p[63]/2+p[64]/2:,.0f}, {p[0]:,.0f} to {p[-1]:,.0f}', f'mean, median and extremes of the single films\' own 90th percentile, {law}, model, ns', 'report/data/15-single-films.csv')
heavy = [r for r in F if r['law'] == 'laplace']
x, y = [[-float(r['deepest_site_meV']) for r in heavy], [math.log(float(r['own_p90_ns'])) for r in heavy]]
rank = lambda v: np.argsort(np.argsort(v))
add('rank', f'{np.corrcoef(rank(x), rank(y))[0, 1]:.2f}', 'rank correlation between depth and slowness over the 128 Laplace films', 'report/data/15-single-films.csv')
add('has deep', f"{sum(v > 210 for v in x)}", 'Laplace films with at least one deep site, entrance plane included', 'report/data/15-single-films.csv')
add('dropping', f"{float(W[-1]['dropping_unfinished_ns']):,.0f}", 'reported 90th percentile at 5,000 ns if unfinished walks are thrown away, 270 K, 10 nm, ns', 'report/data/16-window.csv')
one = max(rows('report/data/06-one-walk.csv'), key=lambda r: float(r['time_ns']))
add('one walk', f"{-float(one['energy_meV']):.0f}, {float(one['time_ns']):,.0f}, {float(one['time_ns'])/50:.0f}%, plane {one['plane']}", 'depth, time and place of the longest stay in the drawn walk', 'report/data/06-one-walk.csv')
for arm, word in (('coupled 10', 'first test, 10 nm'), ('coupled 16', 'first test, 16 nm'), ('separate 16', 'second set of films, 16 nm')):
    q = T[arm, '0.9']
    add(f'first {arm}', f"{ns(q['model_ns'])} and {ns(q['observed_ns'])}", f'90th percentile, model and walks, {word}, ns', 'tail/quantiles.csv')
q = T['coupled 16', '0.5']
add('first median', f"{ns(q['model_ns'])}", 'model median, first test, 16 nm, ns', 'tail/quantiles.csv')
median = next(r for r in json.loads(Path('tail/results.json').read_text())['replays'] if r['name'].startswith('Median'))
times = [t for t, *_ in median['steps']]+[median['end_ns']]
stay = {}
for (_, *site), start, end in zip(median['steps'], times, times[1:]):
    stay[tuple(site)] = stay.get(tuple(site), 0)+end-start
place, longest = max(stay.items(), key=lambda x: x[1])
add('median walk', f"{len(median['steps'])}, {median['end_ns']:.0f}, {100*longest/median['end_ns']:.0f}%, {-median['energy_meV'][place[0]][place[1]]:.1f}", 'stops, duration in ns, share on one site and its depth in meV, for the walk of median duration', 'tail/results.json')
early = next(r for r in rows('tail/checkpoints.csv') if r['arm'] == 'coupled 16' and r['checkpoint_ns'] == '500')
add('first at 500', f"{100*float(early['observed']):.0f}", 'percent of walks inside at 500 ns, first test, 16 nm', 'tail/checkpoints.csv')
z = {r['quantity']: r for r in rows('transfer/reference.csv')}
add('solver', '3.6 × 10⁻¹² and 10⁻⁹', 'largest difference between the two solvers in survival, and the limit', 'transfer/reference.csv')
assert z['survival']['largest_difference'] == '3.6e-12'
add('early', '340 and 2.1', 'time until which the Laplace films have fewer carriers left, ns, and the largest lead, points', 'test_transfer.py')
add('tests', '56', 'automated tests', 'test_report.py')
P = {(r['walks_follow'], r['length_nm']): 100*float(r['flagged']) for r in rows('tail/sensitivity.csv')}
add('band power', ', '.join(f"{P[n, x]:.0f}%" for n in ('field 5% low', 'field 10% low', '295 K', 'half collector rate') for x in ('10', '16')), 'repeats flagged by the band of the first test for a wrong law, field 5% low, 10% low, 295 K, half collector rate, each at 10 and 16 nm', 'tail/sensitivity.csv')
add('band films', '64 and 295', 'development films of the sensitivity check, and its wrong temperature in K', 'tail-design.md')
settings = ['300', '270', '10', '16', '8', '20', '70', '210', '1', '128', '32', '4,096', '5,000', '500', '1,000', '2,000', '4,000', '99', '95', '90', '90th', '50', '0', '3', '2', '4,000', '0.02', '30', '3.14', '8,192', '5', '40', '256', '4', '6', '7', '11']
text = json.dumps(dict(note='Every number quoted in README.md, article.md and report/*.md. Settings are fixed inputs and counts by design.', settings=settings, numbers=N), indent=1, ensure_ascii=False)+'\n'
if '--check' in sys.argv:
    assert Path('report/numbers.json').read_text() == text, 'report/numbers.json is out of date'
else:
    Path('report/numbers.json').write_text(text)
print(len(N), 'numbers')
