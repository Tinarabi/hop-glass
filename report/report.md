# The slowest carriers in a disordered film

What decides when the last tenth of the charge leaves, and can a model be trusted beyond the time that was simulated?

## Summary

![Drawing of the whole story. Two films drawn from laws of equal spread, one with a very deep hole that holds a carrier. Below, what held, what failed and what stays open](figures/01-story.svg)

*Figure 1. The whole story. The ground is a sketch and the numbers are model values.*

A charge carrier in a disordered organic film sits, waits and hops. Most carriers cross a thin film quickly and a few take very much longer. This report asks when 90% of the carriers have left, in films that are simulated from beginning to end.

For two sets of 128 films at 16 nm and 300 K, the energy laws have the same mean and standard deviation. Their shapes differ. In the Gaussian set the model puts the 90% mark at 3,354 ns. In the set with heavier tails, drawn from a Laplace law, it lies at 28,657 ns, which is 8.5 times as long (95% interval 5.5 to 13.4). Exchanging only the very deep sites between the two sets, 0.9 per film on average, moves nearly all of that change.

The model was checked against 8,192 new random walks under two conditions that were fixed in advance. All 20 of 20 comparisons lie inside a 99% band that was also fixed in advance. The walks end at 5,000 ns. The value 28,657 ns lies beyond them, so it is a prediction of the model and was not seen in any walk. Walks and model share the same sites and hop rates. Their agreement checks a calculation. It says nothing about a real film, and no real film was measured.

## The question

Send a pulse of charge into one side of a thin film and wait for it on the other side. In an ordered crystal the pulse arrives as a sharp front. In a disordered film it smears out. The first carriers arrive early, the bulk follows, and a tail drags on. That tail matters in practice. It limits how fast a device can be switched, and it is easy to miss, because every experiment and every simulation stops at some point.

The median time does not describe the tail. A better number is the time by which 90% of the carriers have left, the 90th percentile. This report also calls it the 90% mark. It has a drawback. If more than a tenth of the carriers are still inside when the watching ends, the number has not been seen.

This leads to two questions.

1. Can a model that never rolls dice predict the slowest tenth of carriers that do?
2. When the disorder changes shape and keeps its size, which feature of the landscape decides how late the slowest tenth is?

## The picture

![Drawing of a carrier hopping along tilted, uneven stepping stones, with one very deep site and a clock beside it](figures/02-idea.svg)

*Figure 2. The idea. Hops downhill are quick. Hops uphill need thermal energy and become rare as the step grows.*

Think of a walker on uneven steps that tilt gently towards the exit. The field supplies the tilt. Heat supplies random kicks. A small hollow costs a moment. A deep hollow costs a very long time, because the kick it needs is rare, and the rarity grows exponentially with the depth.

So the average hollow may say little about the slowest walker. The deepest hollow on its way may say nearly everything. That is the suspicion that the rest of the report tests.

## The model

### Sites and hops

The film is a grid. Neighbouring sites are 1 nm apart. The carrier starts on a random site of the entrance plane and leaves when it first reaches plane 10 or plane 16, depending on the thickness studied. Each plane has 8 sites joined into a ring. Each site $i$ has a random energy $\epsilon_i$ that never changes. A field of 20 MV/m lowers the energy by 20 meV per plane.

A hop from site $i$ to a neighbour $j$ happens at the Miller–Abrahams rate [1]

$$
w_{ij}=w_0\exp\left[-\frac{\max(0,\Delta U_{ij})}{k_BT}\right],\qquad \Delta U_{ij}=\epsilon_j-\epsilon_i-eE\,\Delta x .
$$

Here $\Delta U_{ij}$ is the energy change of the hop, $e$ the charge, $E$ the field, $\Delta x$ the step along the field, $k_B$ the Boltzmann constant and $T$ the temperature. In words: a hop that goes down runs at the full rate $w_0$ of 1 per ns, and a hop that goes up is slowed by a Boltzmann factor. At 300 K the thermal energy $k_BT$ is 25.9 meV.

### How long a carrier waits

The carrier waits on a site for a random time whose mean is one over the sum of the rates that lead away. For a single site of depth $d$ below level neighbours this gives a mean wait of

$$
\tau(d)=\frac{e^{d/k_BT}}{w_0\left(e^{\delta/k_BT}+2+e^{-\delta/k_BT}\right)},
$$

where $\delta$ is the 20 meV that the field supplies over one plane. The wait grows exponentially with the depth. A site 210 meV deep holds a carrier for about 730 ns on average.

![Drawing of three holes of growing depth, each with a carrier and a clock. The deepest, 210 meV, holds its carrier for about 730 ns](figures/03-waiting.svg)

*Figure 3. Depth adds and waiting multiplies. At 300 K a climb that is 60 meV higher makes a hop about ten times rarer.*

### Two kinds of disorder with the same size

The Gaussian law is the usual choice for such films [2]. The second law used here is the Laplace law

$$
f(\epsilon)=\frac{1}{2b}\,e^{-|\epsilon|/b},\qquad b=\frac{\sigma}{\sqrt2}.
$$

Both have mean zero and the same standard deviation $\sigma$ of 70 meV. The Laplace law has more sites close to the mean and more sites very far from it. Sites below −210 meV, three standard deviations down, make up 0.13% of the Gaussian law and 0.72% of the Laplace law, 5.3 times as many. These are called deep sites in this report.

![Two panels with the Gaussian and the Laplace law on a linear and on a logarithmic axis](figures/04-two-laws.svg)

*Figure 4. Two laws with the same mean and the same spread. On the logarithmic axis the difference in the far tail is plain. Data: `data/04-two-laws.csv`.*

Each Laplace film has a Gaussian partner. Both start from the same list of uniform random numbers, so the ranking of the sites from deepest to highest is the same in both. The two laws can then be compared site by site.

## Two routes to the answer

![Drawing of the two routes. On the left walkers move towards an exit until a clock stops them. On the right probability drains from a row of sites](figures/05-routes.svg)

*Figure 5. Two routes to the share of carriers still inside.*

### Route one: random walks

Draw a waiting time, draw a neighbour, move, repeat. This follows the model literally. It needs many walks, and it ends when patience ends. Here every condition has 128 films with 32 walks each, so 4,096 walks, and every walk is followed for at most 5,000 ns. A walk through 16 nm must pass plane 10 on its way, so one walk gives both thicknesses.

![Two maps of one film: site energies above, and below the time that one walk spent on each site](figures/06-one-walk.svg)

*Figure 6. One of the walks that never finished. It crossed most of the film and then sat on one site at −188 meV in plane 14 for 4,793 of its 5,000 ns, 96% of the time. This site is not even deep by the definition above. Data: `data/06-one-walk.csv`.*

### Route two: no dice at all

For one fixed film, let $p$ be the list of probabilities of finding the carrier on each site. It changes as $p'=pQ$, where the matrix $Q$ holds the hop rates. Probability is lost only at the exit. Because every hop inside the film and its reverse differ by a Boltzmann factor, $Q$ can be rescaled into a symmetric matrix. Its eigenvalues $-r_k$ then give the share of carriers still inside at any time $t$,

$$
S(t)=\sum_k a_k\,e^{-r_kt}.
$$

The weights $a_k$ follow from the eigenvectors and the starting plane. Nothing is stepped forward in time, so later times cost nothing extra.

For a set of films, $S(t)$ is averaged over the films first. The 90th percentile is the time at which that average falls to 10%. The order matters. The alternative, taking each film's own 90th percentile and averaging those, answers another question and gives 680,727 ns in place of 28,657 ns for the Laplace films, because a single stubborn film can dominate it.

## The test

A first test at 300 K with Gaussian disorder had worked: at 16 nm the model gave 2,992 ns and the walks 3,063 ns. One success in one setting is weak evidence. The [design](../transfer-design.md) therefore fixed two new conditions before any of their walks were run.

![Drawing of the test in five steps: write the rules down, run the walks, compare 20 points, a control that must fail, and what would have sunk the claim](figures/07-test.svg)

*Figure 7. The test. The two routes share the energies and the hop rates and nothing else.*

The design fixed the following.

- **The times of comparison:** 500, 1,000, 2,000, 4,000 and 5,000 ns, for 10 and 16 nm. That makes 20 comparisons.
- **The allowed gap:** a band that walks would keep to at all 20 comparisons in 99% of repeats if the model is right.
- **What would prove the claim wrong:** a point outside the band with no error in the rates.
- **A control that must fail:** the same walks are also compared with the model for 300 K and Gaussian disorder, which they do not follow. A band that accepts them would be too loose to mean anything.
- **What cannot be claimed:** a 90th percentile counts as seen only if at most 10% of the walks remain at 5,000 ns.

## Results

### The model predicts the walks

![Two panels of survival against time. Blue points from walks lie on the orange model curves up to 5,000 ns](figures/08-survival.svg)

*Figure 8. Carriers still inside a 16 nm film. Blue points are 4,096 walks per panel, with the 99% band behind them. The orange curve is the model for the same films, dotted where nothing was followed. The dashed curve is the model for the same sites with Gaussian disorder at 300 K. Data: `data/08-survival.csv`.*

**All 20 of 20 comparisons lie inside the band.** The largest gap between walks and model is 1.7 percentage points. The control fails at all 20, as it should. There the walks lie 3.7 to 20.6 points above the curve.

![Two panels with twenty rows. Differences from the right model lie inside grey bands, differences from the wrong model lie far to the right](figures/09-twenty-comparisons.svg)

*Figure 9. Every comparison. Left, the walks against the model for their own conditions. Right, the same walks against the model for the wrong conditions. The grey bars are the allowed gap. Data: `data/09-twenty-comparisons.csv`.*

### The median hides the difference

| 16 nm film | Half are out (ns) | 90% are out (ns) | Walks at 5,000 ns |
|---|---:|---:|---|
| Gaussian, 300 K, first test | 699 | 2,992 | 90% mark seen at 3,063 ns |
| Gaussian, 270 K | 1,309 | 7,631 | 15.8% still inside |
| Laplace, 300 K | 1,268 | 28,657 | 25.1% still inside |

*Table 1. Model values. In the last two rows the 90% mark lies beyond the walks.*

The colder film and the heavy-tailed film have nearly the same median, 1,309 and 1,268 ns. Their slowest tenths differ by a factor of 3.8. Someone who reports only the median would call the two films alike.

![Median and 90 percent marks of three films on a logarithmic time axis](figures/10-median-and-tail.svg)

*Figure 10. Time until half and until 90% are out of a 16 nm film. Orange lines are 95% intervals for other films from the same law. Blue points are the walks, where they reached the mark. Data: `data/10-median-and-tail.csv`.*

Each condition can be compared with its own sites at 300 K and Gaussian disorder. Cooling by 30 K doubles the 90% mark. Heavier tails multiply it by 5.6 in the 10 nm film and by 8.5 in the 16 nm film.

![Ratio of the 90 percent mark to that of the matched Gaussian films, with intervals](figures/11-ratios.svg)

*Figure 11. The slowdown of the 90% mark, with 95% intervals from redrawing the films together with their partners. Data: `data/11-ratios.csv`.*

### The heavy-tailed film is faster at first

The Laplace film is not slower at every moment. Until about 340 ns it has fewer carriers left than its Gaussian partner, by up to 2.1 points. A likely reason is that most of its sites lie closer to the mean, so a carrier that misses the deep sites crosses smoother ground. A measurement that stops early could rank the two films the wrong way round.

![Difference between the shares still inside the two films against time. It dips below zero until 340 ns and then rises far above](figures/12-early-lead.svg)

*Figure 12. Share still inside the Laplace films minus that inside the matched Gaussian films, 16 nm, model. Data: `data/12-early-lead.csv`.*

### The deep sites are the cause

A correlation would not prove that the deep sites are responsible. An exchange can test it inside the model. Because the two sets share their ranking, only the deep sites need to be swapped and everything else stays.

![Drawing of two partner films. The deep site of one is put into the other, or levelled. Below, the four model times](figures/13-swap.svg)

*Figure 13. The exchange experiment.*

![Model times for four sets of films: with and without the deep sites](figures/14-exchange.svg)

*Figure 14. The exchange, 16 nm films at 300 K. Green rows contain the deep Laplace sites, grey rows do not. Data: `data/14-exchange.csv`.*

Give the Gaussian films the deep sites and their 90% mark moves from 3,354 to 32,490 ns. Level those sites in the Laplace films and it falls from 28,657 to 4,162 ns. The change concerns about 1 site in 140. The median moves much less, from 790 to 1,046 ns in the first case.

This exchange was added after the design was fixed. No walks were run on exchanged films, so it is a statement about the model.

### Film by film

For this report the 90% mark of every single film was also calculated.

![Scatter plot: the deeper the deepest site of a film, the later 90 percent of the carriers have left it](figures/15-single-films.svg)

*Figure 15. Each point is one film. The dashed line is the mean wait on one isolated site of that depth, from the formula above. It is not a fit. Made for this report. Data: `data/15-single-films.csv`.*

Over the 128 Laplace films the depth of the deepest site and the 90% mark have a rank correlation of 0.94. The points follow the slope of the single-site formula and mostly lie above it. The formula counts one visit to a site, and a carrier can return to a deep site many times. Of the 128 Laplace films, 78 hold at least one deep site. The film with the deepest one has a 90% mark far beyond the 5,000 ns walk horizon.

## What goes wrong when unfinished walks are dropped

At 10 nm and 270 K the walks do reach the 90% mark, at 4,004 ns. The model says 4,096 ns. This makes it a good place to try a common shortcut: keep only the walks that finished.

![Reported 90 percent mark against the length of the observation, for two ways of treating unfinished walks](figures/16-window.svg)

*Figure 16. Orange: the 90% mark calculated from finished walks alone. Blue: the mark with unfinished walks counted, which exists only once 90% have left. Made for this report. Data: `data/16-window.csv`.*

The shortcut always returns a number, and the number grows with the observation time. Even at 5,000 ns it says 2,308 ns, little more than half the right value. Counting the unfinished walks gives no answer until late, and then the right one. "Not reached" is a result.

## Checks

| Check | Outcome |
|---|---|
| Two routes at 20 points fixed in advance | 20 of 20 inside the band |
| Control with the wrong conditions | outside at all 20 |
| Third solver, written apart from the second | largest difference in survival $3.6\times10^{-12}$, limit $10^{-9}$ |
| Probability inside plus probability gone | sums to 1 within $10^{-9}$ |
| Automated tests | 56, all pass |

*Table 2. What was checked.*

A band that never raises a flag proves nothing, so its reach matters. For the first test this was tried on the 64 films used to develop it, by drawing walks from a wrong law. A field 5% too low was flagged in only 28% of repeats at 10 nm and 67% at 16 nm. A reversed field was flagged every time. Small errors in a rate could therefore pass.

![Bars showing how often the band raised a flag for six laws, at 10 and 16 nm](figures/17-band-power.svg)

*Figure 17. How wrong a law must be before the band of the first test notices. This was not repeated for the bands of the two new conditions. Data: `data/17-band-power.csv`.*

The study's [notes](../NOTES.md) and [methods](../methods.md) hold the earlier checks, among them detailed balance, free diffusion on flat ground and a two-plane film with an exact solution.

## Limits

![Drawing of a time line. Up to 5,000 ns walkers checked the model, beyond it only the model speaks. One new 90% mark was reached and three were not](figures/18-beyond.svg)

*Figure 18. Where the check ends. The positions on the line are not to scale.*

- **No material was measured.** The films, the walks and the model are all simulated.
- **The routes share their assumptions.** Both use the same grid, rates and energies. Agreement cannot show that these describe a real film.
- **Three of the four new 90% marks lie beyond the walks.** For those the walks support the curve up to 5,000 ns and nothing after it.
- **The number belongs to these films.** Other sets of 128 Laplace films would give 90% marks from about 16 to 51 µs. In the first test, two sets of films from the same Gaussian law gave 2,992 and 3,955 ns.
- **The film is two-dimensional** and holds one carrier at a time. Real films have three dimensions, many carriers, contacts with their own chemistry, and neighbouring sites with related energies. In three dimensions a carrier has more ways around a deep site.
- **The Laplace law is a test case.** Nothing here says that a real film follows it.

## What to take from it

Someone who simulates or fits charge transport should state how much charge was still inside when the watching stopped, next to every late percentile. Even when two energy laws have equal spread, similar median times can hide large differences in the last tenth. In these films the very deep sites decided it, and the width said little about them.

The most useful next test is a landscape in which neighbouring sites have related energies. Deep sites would then come in groups, and a way around them would be harder to find.

![A closing map: when are the last carriers out, with what decides it, what failed, how it was tested and what stays open](figures/19-map.svg)

*Figure 19. The whole study on one page.*

## Run it again

```sh
python -m venv .venv && . .venv/bin/activate
python -m pip install -r requirements.txt
python -m unittest -q              # the tests
python transfer.py                 # both new conditions
python reference.py transfer       # the third solver
python swap.py                     # the exchange
python report/figures.py           # the figures of this report
python report/quoted.py            # the list of quoted numbers
```

## Symbols

| Symbol | Meaning | Value |
|---|---|---|
| $\epsilon_i$ | energy of site $i$ | random, mean zero |
| $\sigma$ | standard deviation of the energies | 70 meV |
| $E$ | field | 20 MV/m |
| $T$ | temperature | 270 or 300 K |
| $w_0$ | rate of a downhill hop | 1 per ns |
| $S(t)$ | share of carriers still inside at time $t$ | |
| $r_k$, $a_k$ | decay rates of one film and their weights | from the matrix $Q$ |

## References

1. A. Miller and E. Abrahams, Impurity conduction at low concentrations, *Physical Review* **120**, 745 (1960).
2. H. Bässler, Charge transport in disordered organic photoconductors, *physica status solidi (b)* **175**, 15 (1993).
