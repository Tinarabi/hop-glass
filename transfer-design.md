# Design of the transfer test

Written after a pilot on eight maps (seeds 500000–500007) and before any walk on the maps below.

**Question.** The mixture model predicted the slowest tenth of the walks at 300 K with Gaussian disorder. Does it still do so in a colder film, and when the site energies follow another law with the same mean and standard deviation?

**Conditions.** Lattice, width 8, 20 MV/m, 70 meV standard deviation, 5000 ns and the five checkpoints are unchanged.

| Case | Disorder | Temperature | Map seeds | First walk seed |
|---|---|---:|---|---:|
| cold | Gaussian | 270 K | 510000–510127 | 51000000 |
| laplace | Laplace, density exp(−\|ε\|/b)/(2b) with b = 70/√2 meV | 300 K | 520000–520127 | 52000000 |

Each case has 128 maps with 32 walks. Walk seeds add 1000 × map index + walk index. One walk through 16 nm supplies both films, so the thicker film is slower by construction. The independent units are maps.

**Same sites, two laws.** Every map starts from uniform numbers. One set gives a Gaussian and a Laplace map with the same ranking of sites. Ratios to Gaussian disorder at 300 K use these matched maps and resample them together.

**Primary check.** Four arms, five checkpoints each, one simultaneous 99% band as in the [long follow-up](tail-design.md): 200,000 model repeats per arm at level 0.0025. Every point outside is flagged and kept. After a violation, compare rates and survival with the second solver, then report it. No seed is exchanged.

**Adverse control.** The same walks are judged by the old condition, Gaussian at 300 K on the matched maps. A useful band must reject it in each of the four arms. If it does not, the check is too weak in that arm and this is reported.

**Quantiles.** Average survival over maps first, then invert. An observed 90th percentile exists only if at most 10% of walks remain at 5000 ns. Otherwise it is right-censored. No walk is extended.

**Secondary result.** Ratio of the model p50 and p90 to the matched Gaussian 300 K maps, with 95% intervals from 4000 redraws of the maps. An interval that contains 1 is reported as unresolved. The pilot suggested slower tails in both cases, so the direction is no surprise. The size is the result.

**Numerical limits.** Survival plus absorbed fraction within 10⁻⁹ of 1. A second solver, with its own rates and its own energy transform, must match survival within 10⁻⁹ and each quantile within 10⁻⁶ in survival.

**What would falsify the prediction.** A checkpoint outside its band without a rate error.

**Limits of the test.** Walks and model share the lattice, the hop rates and the energies. Agreement checks the calculation of the tail and says nothing about a real film.
