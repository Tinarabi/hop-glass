# Notes on all three studies

When does the slowest tenth of the carriers leave a disordered film, and does the master equation predict it?

![Survival in a 16 nm film at 270 K and with Laplace disorder. Walks follow the model up to 5000 ns. At late times both lie far above the matched Gaussian film at 300 K](figures/transfer.png)

**It matched long random walks under two further conditions, chosen in advance: all 20 comparisons lie inside a 99% band fixed beforehand.** Walks and model share the lattice, rates and energies, so this checks the calculation and not a real film. With equal standard deviation, heavier-tailed disorder lengthens the median transit of a 16 nm film by a factor of 1.6 and the 90th percentile by 8.5 (95% interval 5.5 to 13.4). That percentile, 28,657 ns, lies beyond the 5000 ns follow-up and is a model value only. In the model, exchanging the deep sites alone, 0.9 per 16 nm film on average, moves nearly all of the change in this percentile. That check was added after the design. Everything here is simulated.

[Read the article](article.md) · [open the experiment](demo/index.html) · [design](transfer-design.md) · [checkpoints](transfer/checkpoints.csv) · [quantiles](transfer/quantiles.csv) · [ratios](transfer/ratios.csv) · [exchanged sites](transfer/swap.csv) · [every walk](transfer/walks.csv)

| Film | Model p90 (ns) | Walks p90 (ns) | Model p90, same sites, Gaussian at 300 K (ns) |
|---|---:|---:|---:|
| 270 K, 10 nm | 4096 | 4004 | 2058 |
| 270 K, 16 nm | 7631 | not reached | 3663 |
| Laplace, 10 nm | 11,985 | not reached | 2152 |
| Laplace, 16 nm | 28,657 | not reached | 3354 |

## Gaussian disorder at 300 K

![Survival of 4096 simulated walks per film against the mixture model, with the simultaneous 99% band at five checkpoints up to 5000 ns](tail/tail.png)

**On one set of 128 fresh landscapes the 90th percentile of the transit time is 1873 ns in a 10 nm film and 3063 ns in a 16 nm film. The model says 1861 and 2992 ns.** The earlier walks stopped at 500 ns and could not see either value. The setting is 300 K, 70 meV disorder and 20 MV/m.

[Open the page](tail/index.html) and shorten the observation window to see the percentile disappear from the walks while the model value stays.

| Maps, film | Model p90 (ns) | Walks p90 (ns) | Mean of map p90s (ns) | Contact-weighted model p90 (ns) |
|---|---:|---:|---:|---:|
| shared maps, 10 nm | 1861 | 1873 | 2513 | 4763 |
| shared maps, 16 nm | 2992 | 3063 | 3549 | 5517 |
| own maps, 10 nm | 1923 | 1967 | 2281 | 3983 |
| own maps, 16 nm | 3955 | 4094 | 8545 | 27205 |

* **The model predicts the walks on the same maps.** All 20 of 20 checkpoints lie inside a 99% band fixed beforehand. The walk percentiles came 0.7% to 3.5% later than the model, and each model value lies inside the 95% path interval. The band is not sharp: walks in a field 5% too low would have left it in only 28% (10 nm) and 67% (16 nm) of repeats on the development maps.
* **It does not pin down the next set of maps.** At 16 nm two sets of 128 maps gave 2992 and 3955 ns. The 64 maps of the first study gave 3611 ns there, and 1792 ns at 10 nm. The fresh-to-old ratios have 95% intervals reaching from 0.52 to 1.67. All include 1, so a moderate shift would go unnoticed.
* **Average the maps first.** The mean of the maps' own percentiles is a different number, here usually larger. Weights matter as well. If maps with deep entrance sites receive more carriers, the percentile usually rises, but on the first study's 16 nm maps it falls from 3611 to 2768 ns. The largest value, 27205 ns, rests on 2.4 effective maps. One map holds 64% of the weight there, and without it the value is 5855 ns. No walks were weighted this way.
* **Thicker is slower by construction** when both films share a walk, because plane 16 lies behind plane 10. Only the size of the delay is a result. With separate maps the p90 ratio is 2.06, with a 95% interval of 1.52 to 2.85. With shared maps it is 1.61 (1.46 to 1.77). The two ratios differ because the maps differ. Sharing them only narrows the interval.

[Design fixed before the fresh walks](tail-design.md) · [derivation](methods.md#the-slowest-tenth) · [checkpoints](tail/checkpoints.csv) · [quantiles](tail/quantiles.csv) · [film contrasts](tail/contrasts.csv) · [every walk](tail/walks.csv) · [what the band can miss](tail/sensitivity.csv) · [second solver](tail/reference.csv)

## The first 500 ns

At 500 ns on 48 held-out landscapes, **38.72%** of simulated carriers remained in the 10 nm film. The master equation predicted **37.83%** on those same maps. At 16 nm these figures were **68.58%** and **66.72%**. The standard errors of the sampled values are 3.7 and 3.2 points. Variation between landscapes contributes more uncertainty than sampling paths on fixed maps.

[See the figure](survival/comparison.png) or [replay the two selected paths](survival/index.html). Use **Longest wait**, then change the cutoff to 250 ns. The replay shows the full 64-map ensemble. [Inspect the fixed design](design.md), [map-level CSV](survival/maps.csv), [horizon comparisons](survival/summary.csv) or [curve and path data](survival/curves.json). The [derivation](methods.md#survival-from-an-independent-generator) describes the independent generator and uncertainty split.

## Original disorder sweep

At **70 meV** disorder, 35.9% ± 5.3 percentage points of carriers were still in the film after 500 ns. At 40 meV all simulated carriers had arrived by then. These finite-time results show broadening. They cannot establish an asymptotic power law.

[See the figure](study/transit.png) or [follow a single path](study/index.html) locally. Click **Longest wait** to inspect a trap or use the arrow keys to advance the clock. [Download its rates](study/trace.json).

## Run

From this directory on Linux with Python 3.14 run

```sh
python -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.txt
python -m unittest -q
python study.py --quick
python study.py
OPENBLAS_NUM_THREADS=1 python followup.py
OPENBLAS_NUM_THREADS=1 python longrun.py --quick
OPENBLAS_NUM_THREADS=1 python longrun.py
OPENBLAS_NUM_THREADS=1 python reference.py
OPENBLAS_NUM_THREADS=1 python transfer.py
OPENBLAS_NUM_THREADS=1 python reference.py transfer
OPENBLAS_NUM_THREADS=1 python swap.py
python page.py
```

`transfer.py` runs both new conditions. To run them side by side, first start `python transfer.py --case cold` and `python transfer.py --case laplace` in two terminals. `--quick` uses eight pilot maps. `page.py` rebuilds `demo/` and `figures/` from the saved tables.

`longrun.py` follows 19,456 walks to 5000 ns and rebuilds `tail/` in about 70 s on ARM64 Linux at full speed, 2.5 minutes on its four slow cores. Finished maps are kept in `.walks/`, so a stopped run resumes. Delete that folder to start over. `--quick` uses only the development maps and writes `quick-tail/`. `reference.py` repeats every survival value with a separately written solver in 1 to 3 minutes and fails if a limit is missed.

The follow-up builds survival/index.html and its supporting files in about 7 s on ARM64 Linux with one BLAS thread. It uses 64 paired landscapes, each with 24 walks per thickness. The generator is independent of the path sampler.

With a warm font cache on ARM64 Linux using one BLAS thread, the small example took 1.45 s and the principal study 1.73 s. Open quick/index.html or study/index.html directly. The quick version has four maps and eight paths per map over 250 ns. The principal run uses 16 maps and 24 paths per map over 500 ns. Add a tuple of length in nm, temperature in K and disorder in meV to CASES in study.py to extend the scan.

## First passage

Every nearest-neighbor transition has a rate set by the uphill cost after field work. Sample the residence time from an exponential clock and select a neighbor proportionally to its rate. Preserve all unfinished paths.

| Energy SD at 300 K | Median (ns) | 90th percentile (ns) | Still in film at 250 ns |
|---:|---:|---:|---:|
| 0 meV | 15.78 | 28.97 | 0% |
| 40 meV | 49.48 | 118.07 | 1.56% |
| 70 meV | 328.47 | >500 | 60.16% |

The 10 nm strip uses a uniform injection plane and an absorbing exit. [Methods and checks](methods.md) explain the two-dimensional approximation, disorder uncertainty and the homogeneous diffusion test. The hopping model follows the [Miller–Abrahams approach used in organic transport](https://pmc.ncbi.nlm.nih.gov/articles/PMC6876215/). All parameters and trajectories are illustrative.

Inspect [first passages and longest dwells](study/arrivals.csv), [horizon checks](study/summary.csv) and [time-dependent drift](study/transient.csv).
