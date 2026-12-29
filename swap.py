"""Which sites make the Laplace film slow? Exchange only the deep sites between matched maps. Model values, no walks.

Added after the design was fixed. A site is deep if its Laplace energy lies below -3 standard deviations.
"""
from pathlib import Path
import numpy as np
from followup import save_csv
from longrun import SIGMA
from tail import Spectrum, time_quantile
from transfer import CASES, FILMS, MAPS, energies


def swapped(seed):
    plain, heavy = energies('gaussian', seed), energies('laplace', seed)
    deep = heavy < -3*SIGMA
    return {'Gaussian': plain, 'Gaussian with the deep Laplace sites': np.where(deep, heavy, plain),
            'Laplace with those sites made Gaussian': np.where(deep, plain, heavy), 'Laplace': heavy}, int(deep[:-1].sum())


def table():
    maps, deep = zip(*(swapped(CASES['laplace'][0]+i) for i in range(MAPS)))
    rows = []
    for length in FILMS:
        for name in maps[0]:
            spectra = [Spectrum(m[name][:length+1]) for m in maps]
            rows.append(dict(length_nm=length, landscape=name, maps=MAPS, p50_model_ns=time_quantile(spectra, .5),
                             p90_model_ns=time_quantile(spectra, .9)))
    return rows, float(np.mean(deep))


if __name__ == '__main__':
    rows, deep = table()
    save_csv(Path('transfer/swap.csv'), rows)
    for r in rows:
        print(r['length_nm'], f"{r['landscape']:42}", round(r['p50_model_ns']), round(r['p90_model_ns']))
    print('deep sites per 16 nm landscape of 128 film sites:', deep)
