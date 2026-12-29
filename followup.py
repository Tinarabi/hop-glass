"""Finite-state cross-check for the fixed 70 meV design. Lengths in nm, times in ns."""
import csv
import json
from pathlib import Path
import numpy as np
from generator import transient, propagate
from hops import graph, quantile, track

TIMES = np.arange(101) * 5
PATHS = 24
LENGTHS = (10, 16)
SETS = {"original16":slice(0,16), "first32":slice(0,32),
        "all64":slice(0,64), "held48":slice(16,64)}


def simulate(length, index):
    seed = 2400 + index
    energy = np.random.default_rng(seed).normal(0, .070, (length+1, 8))
    s, area = propagate(*transient(energy), len(TIMES)-1)
    links = graph(energy, 300)
    ends, terminal = [], []
    for path in range(PATHS):
        walk_seed = 240000 + 1000*index + path
        a, b, _, dest = track(links, 8, 500., walk_seed)[-1]
        hit = dest is not None and dest[0] == length
        ends.append(b if hit else np.inf)
        terminal.append(0 if hit else b-a)
    return s, area, ends, terminal


def count_tail(probabilities, paths, count):
    """Two-sided tail under the conditional sum of independent Bernoulli indicators."""
    dist = np.ones(1)
    for p in probabilities:
        for _ in range(paths):
            dist = np.convolve(dist, [1-p,p])
    return min(1., 2*dist[:count+1].sum(), 2*dist[count:].sum())


def curves(exact, ends):
    m, n = ends.shape
    sample = (ends[:,:,None] > TIMES).mean(axis=(0,1))
    mean = exact.mean(axis=0)
    # Conditional on the landscapes, each path has its own map probability.
    path_se = np.sqrt((exact*(1-exact)).mean(axis=0)/(m*n))
    map_se = exact.std(axis=0, ddof=1)/np.sqrt(m)
    # Bernstein inversion for a sum of centered, bounded unit-range indicators.
    x = np.log(2*len(TIMES)*len(LENGTHS)/.01)
    offset = x/(3*m*n)
    bound = offset + np.sqrt(offset**2+2*x*path_se**2)
    return dict(sample=sample, exact=mean, residual=sample-mean, conditional_se=path_se,
                map_se=map_se, total_se=np.hypot(path_se,map_se), bound99=bound)


def endpoint(length, name, stop, exact, area, ends, c):
    j = stop//5
    survivor = ends > stop
    censored = np.where(survivor,np.inf,ends).ravel()
    tail = count_tail(exact[:,j], ends.shape[1], int(survivor.sum()))
    return dict(length_nm=length, maps=name, n_maps=len(exact), horizon_ns=stop,
                n_censored=int(survivor.sum()), n_paths=ends.size,
                **{k:v[j] for k,v in c.items()}, count_p=tail,
                rmst_sample_ns=np.minimum(ends,stop).mean(), rmst_exact_ns=area[:,j].mean(),
                median_ns=quantile(censored,.5), p90_ns=quantile(censored,.9))


def replay(ends, terminal):
    restricted = np.minimum(ends,500)
    choose = [np.argmin(abs(restricted-np.median(restricted))), np.argmax(terminal)]
    paths = []
    for idx, label in zip(choose, ['Median restricted time','Longest unfinished wait']):
        i,j = divmod(int(idx), PATHS)
        e = np.random.default_rng(2400+i).normal(0,.070,(11,8))
        g = graph(e,300)
        seed = 240000+i*1000+j
        steps = [dict(entry=a,exit=b,site=site,to=dest,
                      rates=[[x,y,w] for (x,y),w in g[site].items()])
                 for a,b,site,dest in track(g,8,500.,seed)]
        paths.append(dict(label=label, map_seed=2400+i, path_seed=seed, steps=steps,
                          energy_meV=(1000*e).tolist(), collected=bool(np.isfinite(ends[i,j]))))
    return paths


def save_csv(file, rows):
    with file.open('w',newline='') as stream:
        writer=csv.DictWriter(stream,fieldnames=list(rows[0]),lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)


def run(folder):
    folder.mkdir(exist_ok=True)
    data = dict(time_ns=TIMES.tolist(), curves={}, checks={}, pairs=[])
    summary, maps = [], []
    previous = None
    for length in LENGTHS:
        exact, area, ends, terminal = map(np.array,zip(*(simulate(length,i) for i in range(64))))
        if length == 10:
            data['paths'] = replay(ends,terminal)
            previous = exact,ends
        else:
            shorter, arrivals = previous
            if (ends< arrivals).any() or (exact < shorter-1e-10).any():
                raise ArithmeticError('First passage through the shorter strip must precede collection')
            for stop in (250,500):
                j = stop//5
                d = exact[:,j]-shorter[:,j]
                observed = (ends>stop).astype(int)-(arrivals>stop)
                data['pairs'].append(dict(horizon_ns=stop, exact=d.mean(), sample=observed.mean(),
                                          map_se=d.std(ddof=1)/8,
                                          path_se=np.sqrt((d*(1-d)).mean()/ends.size)))
        for i in range(64):
            for stop in (250,500):
                j = stop//5
                maps.append(dict(length_nm=length,map_seed=2400+i,first_path_seed=240000+1000*i,
                                 paths=PATHS,horizon_ns=stop,censored=int(sum(ends[i]>stop)),
                                 exact=exact[i,j],sample=(ends[i]>stop).mean(),
                                 rmst_exact_ns=area[i,j],rmst_sample_ns=np.minimum(ends[i],stop).mean()))
        for name, subset in SETS.items():
            c = curves(exact[subset], ends[subset])
            key = f'{length}_{name}'
            data['curves'][key]={k:a.tolist() for k,a in c.items()}
            for stop in (250,500):
                row = endpoint(length,name,stop,exact[subset],area[subset],ends[subset],c)
                summary.append(row)
                if name == 'held48':
                    data['checks'][key+'_'+str(stop)+'_tail_pass'] = bool(row['count_p'] >= .0025)
                if name == 'all64' and stop==500:
                    data['checks'][key+'_precision_goal'] = bool(row['total_se'] <= .04)
            if name == 'held48':
                data['checks'][key+'_band_pass'] = bool((abs(c['residual']) <= c['bound99']).all())
    save_csv(folder/'summary.csv',summary)
    save_csv(folder/'maps.csv',maps)
    data['summary']=summary
    raw = json.dumps(data,allow_nan=False,separators=(',',':'))
    (folder/'curves.json').write_text(raw+'\n')
    print(data['checks'])
    print(data['pairs'])
    return data


def figure(folder, data):
    import matplotlib.pyplot as plt
    fig,axes = plt.subplots(1,2,figsize=(9,4.1),sharey=True,layout='constrained')
    for ax,length in zip(axes,LENGTHS):
        c = data['curves'][f'{length}_held48']
        y = 100*np.array(c['sample'])
        margin = 200*np.array(c['conditional_se'])
        ax.fill_between(TIMES,np.maximum(0,y-margin),np.minimum(100,y+margin),
                        color='#acd7c6',label='Walks ± 2 conditional SE')
        ax.plot(TIMES,y,color='#006954',lw=1.5)
        ax.plot(TIMES,100*np.array(c['exact']),ls='--',color='#8b311f',label='Master equation')
        ax.scatter(500,y[-1],marker='|',s=170,color='#006954')
        ax.set(xlim=(0,520),ylim=(0,103),xlabel='Time since injection (ns)')
        ax.set_title(f'{length} nm film',loc='left')
        ax.spines[['top','right']].set_visible(False)
        ax.grid(axis='y',alpha=.2)
    axes[0].set_ylabel('Still in film (%)')
    axes[1].legend(loc='lower left',frameon=False)
    fig.suptitle('48 held-out landscapes  /  24 walks each  /  70 meV at 300 K')
    fig.savefig(folder/'comparison.png',dpi=180)
    plt.close(fig)


if __name__ == '__main__':
    out = Path('survival')
    study = run(out)
    figure(out,study)
    view = Path('survival.in').read_text()
    for key, filename in [('DATA','curves.json'),('MAPS','maps.csv'),('SUMMARY','summary.csv')]:
        view = view.replace(key,(out/filename).read_text())
    (out/'index.html').write_text(view)
