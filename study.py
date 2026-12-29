"""Transport under fixed fields. All output directories are local."""
import argparse
import csv
import json
from pathlib import Path
import numpy as np
from hops import graph, track, quantile

CASES=[(10,t,s) for t in (220,300) for s in (0,40,70)]+[(16,300,40)]
WIDTH=8


def write(folder,name,cols,rows):
    with (folder/name).open('w',newline='') as stream:
        writer=csv.writer(stream,lineterminator='\n')
        writer.writerow(cols.split())
        writer.writerows(rows)


def cohort(folder,case,count,per,horizon,arrivals,stats,series):
    length,temp,sigma=case
    times=np.r_[np.arange(1.,11.),np.geomspace(10.,horizon,80)[1:]]
    passages=[]
    displacement=[]
    longest=[]
    for group in range(count):
        seed=2400+group
        e=np.random.default_rng(seed).normal(0,sigma/1000,(length+1,WIDTH))
        g=graph(e,temp)
        subset=[]
        for path in range(per):
            walkseed=240000+group*1000+path
            rows=track(g,WIDTH,horizon,walkseed)
            if case==(10,300,70) and group==path==0:
                export_track(folder,e,g,rows)
            _,end,_,destination=rows[-1]
            hit=destination is not None and destination[0]==length
            subset.append(end if hit else np.inf)
            a,b,(x,y),dest=max(rows,key=lambda r:r[1]-r[0])
            arrivals.append([*case,seed,walkseed,end,int(hit),len(rows)-int(destination is None),
                             b-a,x,y,int(dest is None)])
            longest.append(b-a)
            starts=[row[0] for row in rows]
            xs=[row[2][0] for row in rows]
            if hit:
                starts.append(end)
                xs.append(length)
            displacement.append(np.array(xs)[np.searchsorted(starts,times,side='right')-1])
        passages.append(subset)
    p=np.asarray(passages)
    # Nested checks use identical paths truncated at the shorter cutoff.
    for n in (count//2,count):
        for stop in (horizon/2,horizon):
            a=p[:n]
            censored=np.where(a<=stop,a,np.inf).ravel()
            tail=(a>stop).mean(axis=1)
            se=tail.std(ddof=1)/np.sqrt(n)
            stats.append([*case,n,stop,quantile(censored,.5),quantile(censored,.9),
                          tail.mean(),se,np.median(longest[:n*per]) if stop==horizon else None])
    mean=np.mean(displacement,axis=0)
    current=np.diff(mean,prepend=0)/np.diff(times,prepend=0)
    survival=(p[:,:,None]>times).mean(axis=(0,1))
    series.extend([*case,*line] for line in zip(times,survival,mean,current))
    return times,survival,current


def export_track(folder,e,g,rows):
    trace=[]
    for a,b,i,j in rows:
        trace.append(dict(entry=a,exit=b,site=i,to=j,
                          rates=[[x,y,w] for (x,y),w in g[i].items()]))
    (folder/'trace.json').write_text(json.dumps(dict(energy_meV=(1000*e).tolist(),steps=trace),
                                                allow_nan=False,indent=2)+'\n')


def draw(folder,curves):
    import matplotlib.pyplot as plt
    fig,(a,b)=plt.subplots(2,1,figsize=(7,5.6),sharex=True,layout='constrained')
    for s,col,ls in zip([0,40,70],['#264c73','#bc4517','#006b59'],['-','--','-.']):
        t,p,j=curves[10,300,s]
        a.step(t,p,where='post',color=col,ls=ls,label=f'{s} meV',lw=2)
        b.plot(t,j,color=col,ls=ls,lw=1.6)
    a.set_title('Delayed arrivals in a 10 nm film',loc='left',size=17,pad=30)
    a.text(0,1.05,'Synthetic walks    /    300 K    /    20 MV m⁻¹    /    energy SD in legend',transform=a.transAxes)
    a.legend(frameon=False,ncol=1,loc='lower left',fontsize=9)
    a.set(ylabel='Fraction in film',ylim=(-.05,1.08))
    b.set(xlabel='Time since injection (ns)',ylabel='Mean drift (nm/ns)',xscale='log')
    b.axhline(0,color='#87929e',lw=.8)
    for ax in (a,b):
        ax.spines[['top','right']].set_visible(False)
        ax.grid(axis='y',alpha=.15)
    fig.savefig(folder/'transit.png',dpi=150)
    plt.close(fig)
    t,p,_=curves[10,300,70]
    d=json.loads((folder/'trace.json').read_text())
    d.update(t=t.tolist(),p=p.tolist())
    (folder/'index.html').write_text(Path('view.in').read_text().replace('DATA',json.dumps(d)))


def run(quick=False):
    count,per,horizon=(4,8,250) if quick else (16,24,500)
    folder=Path('quick' if quick else 'study')
    folder.mkdir(exist_ok=True)
    stats,arrivals,series=[],[],[]
    curves={case:cohort(folder,case,count,per,horizon,arrivals,stats,series) for case in CASES}
    cols='length_nm temp_K sigma_meV '
    write(folder,'arrivals.csv',cols+'map_seed path_seed observed_ns arrived hops longest_ns trap_x trap_y trap_censored',arrivals)
    write(folder,'summary.csv',cols+'maps cutoff_ns median_ns p90_ns censored_fraction cluster_se median_max_dwell_ns',stats)
    write(folder,'transient.csv',cols+'time_ns survival mean_x_nm drift_nm_per_ns',series)
    draw(folder,curves)


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--quick',action='store_true')
    run(parser.parse_args().quick)
