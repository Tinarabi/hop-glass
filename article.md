# Equal spread, longer wait

Take two sets of 128 simulated films, 16 nm thick, at 300 K. Their energy laws have the same mean and standard deviation. Paired films even rank the sites in the same order from deepest to highest. The model puts the time for 90% of carriers to leave at about 3.4 µs in one set and 29 µs in the other.

![Share of carriers still inside a simulated film against time. A grey curve for Gaussian disorder falls early. An orange curve for Laplace disorder falls much later, dotted beyond 5000 ns, with dots from random walks on it](report/figures/a08-survival.svg)

*Two energy laws with equal spread and different tails. Carriers still inside a 16 nm film at 300 K, model. Dots are 4096 random walks. Dotted: beyond the walks. Data: [values drawn](report/data/08-survival.csv).*

What differs is the shape of the distribution. The second set has a few more very deep sites, fewer than one per film on average, and they cause nearly all of that extra delay. The first number comes from a model that agreed with random walks on similar landscapes. The second is a model value only. It lies beyond the 5 µs for which walks were followed.

## A carrier on rough ground

In a disordered organic film a charge does not glide through a band. It sits on one molecule or segment, waits, and hops to a neighbour. The simplest picture of that motion is a grid of sites with random energies that never change. Here the grid spacing is 1 nm, the film is 10 or 16 planes thick, and each plane has eight sites joined into a ring. A field of 20 MV/m tilts the ground by 20 meV per plane.

![A row of energy levels that steps gently downwards to the exit, with one level far below the rest](report/figures/a02-idea.svg)

*Figure 1. A tilted row of sites. Downhill hops are quick, uphill hops are rare, and one very deep site can hold a carrier for a long time.*

A hop from site *i* to site *j* has the rate introduced by Miller and Abrahams [1],

$$
w_{ij}=w_0\,\exp\!\left[-\frac{\max(0,\Delta U_{ij})}{k_BT}\right],\qquad
\Delta U_{ij}=\epsilon_j-\epsilon_i-eE\,\Delta x .
$$

Here $\epsilon_i$ is the energy of site *i*, $E$ the field, $e$ the charge of the carrier and $\Delta x$ the step along the field. Downhill hops all run at $w_0$ = 1 per ns. Uphill hops are slower by a Boltzmann factor, and the waiting time on a site is exponential with mean one over the sum of its outgoing rates.

The consequence of that exponential is severe. Put a site 210 meV below level neighbours. At 300 K, where the thermal energy $k_BT$ is 25.9 meV, the carrier waits about 730 ns there on average, while on flat ground the whole film empties in tens of nanoseconds.

## The tenth you do not see

The 90th percentile is the time by which 90% of the carriers have left. It is the number that says when a pulse of charge is truly gone, and it is easily lost. Follow walks on 128 Gaussian landscapes for only 500 ns and 63% of them are still inside the 16 nm film. One can report that fraction, but not when 90% will have left.

The tempting shortcut is to keep only the walks that finished. It always returns a number. In a film at 270 K and 10 nm, where the true value can be reached, the shortcut still reports little more than half of it after 5000 ns of watching.

![The reported 90% mark against the length of observation. Dropping unfinished walks gives a rising curve far below the model. Counting them gives a short line near the model at late times](report/figures/a16-window.svg)

*Figure 2. An answer that is always available and always too low. Simulated walks, 270 K, 10 nm. Made for this report. Data: [values drawn](report/data/16-window.csv).*

There is a second route that needs no dice. For a fixed landscape, let $p$ list the probability of being on each site. It obeys a linear equation, $p' = pQ$, where $Q$ holds the hop rates. Probability is lost at the collector, the plane where a carrier leaves for good. Each hop inside the film and its reverse are related by a Boltzmann factor, which is called detailed balance. A rescaling therefore makes $Q$ symmetric, and its eigenvalues $-r_k$ give the survival at any time,

$$
S(t)=\sum_k a_k\,e^{-r_k t}.
$$

The average of $S(t)$ over landscapes comes first, and only then the question when that average reaches 10%. The order matters. Averaging each landscape's own 90th percentile gives another number, often far larger, because a single stubborn landscape can dominate it.

A first test followed walks on those 128 Gaussian landscapes for 5000 ns. The model put the 90th percentile at 2992 ns for 16 nm, and the walks gave 3063 ns.

## Two conditions chosen in advance

Agreement at one setting is a weak result. The [design](transfer-design.md) fixed two more before any of their walks were run: the same kind of film cooled to 270 K, and a film at 300 K whose energies follow a Laplace law,

$$
f(\epsilon)=\frac{1}{2b}\,e^{-|\epsilon|/b},\qquad b=\frac{70\ \text{meV}}{\sqrt2}.
$$

Its standard deviation is 70 meV, like the Gaussian. Sites more than three standard deviations deep are 5.3 times as common, 0.72% instead of 0.13%.

![Probability density of the site energy on a logarithmic axis. The Laplace law lies far above the Gaussian in the shaded region of deep sites](report/figures/a04-two-laws.svg)

*Figure 3. The same width, different far tails. Data: [values drawn](report/data/04-two-laws.csv).*

Each case had 128 new landscapes with 32 walks. Walks and model were compared at 500, 1000, 2000, 4000 and 5000 ns, for two films and two conditions.

![Diagram. One set of random energies feeds the random walks and the model, which are compared at five fixed times within a fixed gap](report/figures/a07-test.svg)

*Figure 4. The test. Both routes share the energies and the hop rates.*

**All 20 comparisons lay inside the 99% band.** As a control, the same walks were set against the model for 300 K and Gaussian disorder. They sat 3.7 to 21 percentage points above its curve and outside its band at all 20. The band can therefore catch a wrong condition of this size. It would not catch every small error: in the first test, a field 5% too low was flagged in only 28% of repeats at 10 nm.

The table gives model times for the 16 nm films and the share of walks still inside at 5000 ns.

| 16 nm film | Median (ns) | 90th (ns) | 90th, walks |
|---|---:|---:|---|
| 270 K, Gaussian | 1309 | 7631 | not reached, 15.8% inside |
| 300 K, Laplace | 1268 | 28,657 | not reached, 25.1% inside |

Compare each film with its own sites at 300 K and Gaussian disorder. Cooling by 30 K multiplies the median by 1.64 and the 90th percentile by 2.08. The Laplace law multiplies the median by 1.60 and the 90th percentile by 8.5, with a 95% interval of 5.5 to 13.4 from redrawing the landscapes. In the 10 nm film the Laplace factors are 1.19 and 5.6.

![Model times until half and 90% of the carriers are out for three films](report/figures/a10-median-and-tail.svg)

*Figure 5. The middle hides the end. At 16 nm the colder film and the heavy-tailed film have nearly the same median and very different last tenths. Data: [values drawn](report/data/10-median-and-tail.csv).*

At 16 nm the two medians nearly coincide, so the median alone would not separate the colder film from the heavier-tailed one. At 10 nm they differ, 592 ns against 459 ns.

## A few deep sites

Are the deep sites really responsible? The two sets of films share their site ranking, so the deep sites can be exchanged and everything else left alone. Call a site deep if its Laplace energy is more than 210 meV below the mean. A 16 nm film has 128 sites inside it and on average 0.9 of them are deep.

| 16 nm film at 300 K, model | 90th percentile (ns) |
|---|---:|
| Gaussian | 3354 |
| Gaussian, deep sites taken from Laplace | 32,490 |
| Laplace, those sites made Gaussian | 4162 |
| Laplace | 28,657 |

*A check added after the design was fixed, on the 128 Laplace landscapes and their partners. [Table](transfer/swap.csv).*

![The 90% mark for four sets of films. The two that contain the deep sites are about ten times later](report/figures/a14-exchange.svg)

*Figure 6. The delay travels with the deep sites. Model values, 16 nm. Data: [values drawn](report/data/14-exchange.csv).*

Exchanging about one site in 140 moves nearly all of the change in the 90th percentile. The median depends on the other sites as well.

The Laplace film is not slower at every moment. At first it is *faster*. In the 16 nm film the model has fewer carriers left until about 340 ns, by up to 2.1 points. A likely reason is that most Laplace sites lie closer to the mean than Gaussian ones, so a carrier that misses the deep sites crosses smoother ground.

## What the walks cannot confirm

Three of the four new 90th percentiles lie beyond 5000 ns. For those the walks confirm the curve up to 5000 ns and nothing after it. The value 28,657 ns is a model prediction for 128 particular landscapes. Redrawing from these landscapes gives a 95% interval of 16 to 51 µs. The remaining case, 10 nm at 270 K, was reached: 4096 ns from the model and 4004 ns from the walks.

Agreement here means that two calculations of the same model give the same answer. They share the grid, the rates and the energies. Real films have three dimensions, correlated energies, many carriers at once and contacts with their own chemistry. None of that was tested. No measured film appears anywhere in this study.

The delay in the thicker film needs care too. Each walk through 16 nm must first cross plane 10, so the thicker film is slower by construction. Only the size of the delay says something.

Walks outside the band with no error in the code would have overturned the main claim. The most useful next test is a landscape with correlated energies, where deep sites come in clusters and a carrier may not find an easy way around.

## Try it

[Open the live experiment](report/experiment.html) and watch all 4096 walks at once, or [the page of the study](demo/index.html) with its tables. On the page of the study, choose the colder landscapes and 10 nm. The walks give a 90th percentile of 4004 ns. Shorten the observation window to 2000 ns and it disappears, while the model keeps its 4096 ns. Then choose the heavier-tailed landscapes and 16 nm, where the walks never reach it, and press **Longest wait**.

To rebuild the new results, follow the [setup](README.md#run-it) and run

```sh
python transfer.py
python reference.py transfer
python swap.py
python page.py
```

The second command recomputes the 20 model values and checks the eight percentiles with a separately written solver. The largest difference in survival was 3.6 × 10⁻¹². [Methods](methods.md#new-conditions) has the details.

## References

1. A. Miller and E. Abrahams, Impurity conduction at low concentrations, *Physical Review* **120**, 745 (1960).
2. H. Bässler, Charge transport in disordered organic photoconductors, *physica status solidi (b)* **175**, 15 (1993). Background for the Gaussian disorder picture.
