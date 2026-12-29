"""Finite-volume master equation on the transient sites. Energy in eV, time in ns."""
import numpy as np


def transient(energy, temperature=300., field=.020):
    """Row generator and separate rates to the absorbing collector.

    Build the two oriented bonds from each undirected lattice bond, using the
    tilted site potential. No kinetic Monte Carlo functions are imported.
    """
    e = np.asarray(energy, dtype=float)
    if (e.ndim != 2 or e.shape[0] < 2 or e.shape[1] < 3 or
            not np.isfinite(e).all() or not np.isfinite([temperature, field]).all()
            or temperature <= 0):
        raise ValueError("Invalid lattice or physical parameters")
    length, width = e.shape[0]-1, e.shape[1]
    n = length*width
    level = (e-field*np.arange(length+1)[:, None]).ravel()
    thermal = 8.617333262145e-5*temperature
    q = np.zeros((n, n))
    loss = np.zeros(n)
    for i in range(n):
        plane, row = divmod(i, width)
        for j in (i+width, plane*width+(row+1) % width):
            uphill = (level[j]-level[i])/thermal
            a, b = np.exp(-max(uphill, 0.)), np.exp(min(uphill, 0.))
            if a == 0 or b == 0:
                raise FloatingPointError("A finite hop rate underflowed")
            if j < n:
                q[i, j] = a
                q[j, i] = b
            else:
                loss[i] = a
    np.fill_diagonal(q, -q.sum(axis=1)-loss)
    p = np.zeros(n)
    p[:width] = 1/width
    return q, loss, p


def propagate(q, loss, p, steps):
    """Survival and integrated survival every five ns, including t=0."""
    n = len(p)
    if (q.shape != (n, n) or loss.shape != (n,) or not np.isfinite(q).all()
            or not np.isfinite(loss).all() or not np.isfinite(p).all()
            or np.any(loss < 0) or not loss.any() or np.any(p < 0)
            or abs(p.sum()-1) > 1e-12 or np.max(abs(q.sum(axis=1)+loss)) > 1e-12
            or not isinstance(steps, int) or not 1 <= steps <= 100):
        raise ValueError("Invalid generator, collector loss, injection or step count")
    # Augment a row probability vector by its integrated survival in ns.
    u = np.eye(n+1)
    u[:n, :n] += q/4
    u[:n, -1] = .25
    if u.min() < 0 or np.max(q.diagonal()) > 0:
        raise ValueError("Need nonnegative rates and at most four exits per ns")
    # exp(Q*5 ns) by uniformization with rate 4/ns and Poisson mean 20.
    # Evaluate the positive polynomial by Horner recurrence.
    op = np.eye(n+1)
    indices = np.diag_indices(n+1)
    for k in range(80, 0, -1):
        op = (op @ u)*(20/k)
        op[indices] += 1
    op *= np.exp(-20.)
    state = np.r_[p, 0.]
    values = np.empty((steps+1, 2))
    for j in range(steps+1):
        values[j] = state[:n].sum(), state[-1]
        state = state @ op
    s, area = values.T
    if (not np.isfinite(values).all() or s.min() < 0 or s.max() > 1+1e-10
            or np.max(np.diff(s)) > 1e-10 or np.min(np.diff(area)) < -1e-10
            or np.max(area-5*np.arange(steps+1)) > 1e-8):
        raise ArithmeticError("Survival or restricted mean outside its physical range")
    return np.clip(s, 0, 1), area
