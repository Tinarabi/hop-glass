"""One positive carrier in a 2D disordered strip. eV, nm, ns, K."""
import math
from random import Random
import numpy as np

KB=8.617333262145e-5
MOVES=((1,0),(-1,0),(0,1),(0,-1))


def rate(delta,temp):
    """Nearest-neighbor prefactor including tunneling is 1/ns."""
    if temp<=0 or not math.isfinite(temp) or not math.isfinite(delta):
        raise ValueError('Invalid temperature or energy')
    w=math.exp(-max(delta,0)/(KB*temp))
    if w==0:
        raise FloatingPointError('Hop underflow. Rescale energy or use log rates.')
    return w


def graph(energies,temp,field=.020,closed=False):
    """Quenched jump graph. field is in V/nm. The collector has no exits."""
    e=np.asarray(energies,dtype=float)
    if e.ndim!=2 or len(e)<2 or e.shape[1]<3 or not np.isfinite(e).all():
        raise ValueError('Need a finite strip at least two by three')
    nx,ny=e.shape
    links={}
    for i in np.ndindex(e.shape):
        x,y=i
        links[i]={}
        if x==nx-1 and not closed:
            continue
        for dx,dy in MOVES:
            j=(x+dx,(y+dy)%ny)
            if 0<=j[0]<nx:
                links[i][j]=rate(e[j]-e[i]-field*dx,temp)
    return links


def event(weights,rng):
    if any(w<0 or not math.isfinite(w) for w in weights.values()):
        raise ValueError('Invalid rates')
    total=math.fsum(weights.values())
    if not total:
        return math.inf,None
    u=rng.random()
    while u==0:
        u=rng.random()
    delay=-math.log(u)/total
    residual=rng.random()*total
    for target,w in weights.items():
        residual-=w
        if residual<0:
            return delay,target
    # Guard the rightmost rounding tie.
    return delay,next(t for t,w in reversed(weights.items()) if w>0)


def track(links,width,horizon,seed):
    """List of (entry,exit,site,destination) with None for right censoring."""
    if not horizon>0 or not np.isfinite(horizon):
        raise ValueError('Invalid horizon')
    rng=Random(seed)
    site=(0,rng.randrange(width))
    rows=[]
    t=0.
    while t<horizon and links[site]:
        dt,target=event(links[site],rng)
        if t+dt<=t:
            raise FloatingPointError('Clock stalled')
        if t+dt>horizon:
            rows.append((t,horizon,site,None))
            break
        rows.append((t,t+dt,site,target))
        site=target
        t+=dt
    return rows


def quantile(times,q):
    """Empirical inverse CDF. Use infinity as the unobserved-arrival sentinel."""
    x=sorted(times)[math.ceil(len(times)*q)-1]
    return None if math.isinf(x) else float(x)
