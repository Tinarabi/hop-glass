"""Long-time survival of a mixture of fixed maps. Energy in eV, length in nm, time in ns."""
import math
import numpy as np
from generator import transient

KT = 8.617333262145e-5


class Spectrum:
    """Survival, restricted mean and absorbed fraction of one map at any time.

    The rates obey detailed balance in the tilted potential, so a diagonal
    rescaling turns the generator into a symmetric matrix. Its eigenvalues give
    S(t) = sum_k a_k exp(-r_k t) without stepping through time. The absorbed
    fraction uses the collector rates and shares no weights with S.
    """

    def __init__(self, energy, temperature=300., field=.020, collector=1.):
        energy = np.asarray(energy, dtype=float)
        q, loss, p = transient(energy, temperature, field)
        if collector != 1:                       # deliberately wrong exit rate
            q[np.diag_indices(len(q))] += (1-collector)*loss
            loss = collector*loss
        u = (energy-field*np.arange(len(energy))[:, None])[:-1].ravel()/(KT*temperature)
        half = np.exp(-(u-u.mean())/2)
        sym = half[:, None]*q/half
        if np.max(abs(sym-sym.T)) > 1e-10:
            raise ArithmeticError('Rates violate detailed balance')
        value, vector = np.linalg.eigh((sym+sym.T)/2)
        self.rate = -value
        if self.rate.min() <= 0:
            raise ArithmeticError('A map without escape has no finite quantile')
        start = (p/half) @ vector
        self.alive = start*(half @ vector)
        self.exit = start*((half*loss) @ vector)/self.rate

    def survival(self, t):
        return np.exp(-np.multiply.outer(np.asarray(t, float), self.rate)) @ self.alive

    def absorbed(self, t):
        return -np.expm1(-np.multiply.outer(np.asarray(t, float), self.rate)) @ self.exit

    def restricted_mean(self, t):
        return -np.expm1(-np.multiply.outer(np.asarray(t, float), self.rate)) @ (self.alive/self.rate)


def weights(values):
    w = np.asarray(values, dtype=float)
    if w.ndim != 1 or not len(w) or not np.isfinite(w).all() or w.min() < 0 or w.sum() <= 0:
        raise ValueError('Need finite nonnegative map weights with a positive sum')
    return w/w.sum()


def mixture(spectra, t, w=None):
    """Survival of the mixture: average the maps at fixed time, never their quantiles."""
    w = weights(np.ones(len(spectra)) if w is None else w)
    if len(w) != len(spectra):
        raise ValueError('One weight per map')
    return sum(a*s.survival(t) for a, s in zip(w, spectra))


def time_quantile(spectra, level, w=None):
    """First time at which a fraction `level` of the mixture has arrived."""
    if not 0 < level < 1:
        raise ValueError('Quantile level must lie strictly between zero and one')
    w = weights(np.ones(len(spectra)) if w is None else w)
    if len(w) != len(spectra):
        raise ValueError('One weight per map')
    rate = np.array([s.rate for s in spectra])
    alive = w[:, None]*np.array([s.alive for s in spectra])
    gap = lambda t: float((alive*np.exp(-rate*t)).sum())-(1-level)
    low, high = 0., 1.
    while gap(high) > 0:
        low, high = high, 2*high
        if high > 1e15:
            raise ArithmeticError('Quantile beyond 1e15 ns')
    while high-low > 1e-12*high:
        middle = (low+high)/2
        if middle in (low, high):
            break
        low, high = (middle, high) if gap(middle) > 0 else (low, middle)
    return high


def contact_weights(energies, temperature=300.):
    """Relative carrier supply if a map received walks in proportion to exp(-e/kT) at the entrance."""
    return weights([np.exp(-np.asarray(e)[0]/(KT*temperature)).sum() for e in energies])


def draw_counts(exact, paths, draws, rng):
    """Survivor counts summed over maps for simulated repeats of the whole arm."""
    total = np.zeros((draws, exact.shape[1]))
    for row in exact:
        alive, before = np.full(draws, paths), 1.
        for j, s in enumerate(row):
            alive = rng.binomial(alive, min(1., s/before) if before > 0 else 0.)
            total[:, j] += alive
            before = s
    return total


def envelope(exact, paths, level, draws, rng):
    """Simulated band for the pooled survivor count, simultaneous over the columns.

    exact holds one row per map and one column per increasing checkpoint. Walks
    are independent given the maps. The same walk is followed over all columns.
    """
    exact = np.asarray(exact, float)
    if exact.ndim != 2 or np.any(np.diff(exact, axis=1) > 1e-10) or exact.min() < 0 or exact.max() > 1+1e-10:
        raise ValueError('Need survival by map and increasing checkpoint')
    exact = np.clip(exact, 0, 1)
    total = draw_counts(exact, paths, draws, rng)
    centre = exact.sum(axis=0)*paths
    sd = np.sqrt((exact*(1-exact)).sum(axis=0)*paths)
    safe = np.where(sd > 0, sd, 1.)
    extreme = np.max(abs(total-centre)/safe, axis=1)
    critical = float(np.quantile(extreme, 1-level, method='higher'))
    n = paths*len(exact)
    return dict(centre=centre/n, sd=sd/n, critical=critical,
                low=(centre-critical*sd)/n, high=(centre+critical*sd)/n)


def violations(sample, band):
    """Checkpoints outside the band. The small slack is floating point only."""
    sample = np.asarray(sample, float)
    return (sample < band['low']-1e-12) | (sample > band['high']+1e-12)


def arrival_quantile(times, level, horizon):
    """Empirical quantile, or None while the observed survival stays above 1-level."""
    x = np.sort(np.where(np.asarray(times, float) <= horizon, times, np.inf))
    value = x[math.ceil(len(x)*level-1e-9)-1]
    return None if math.isinf(value) else float(value)
