# Long follow-up design

Written before any walk on the fresh maps. The 64 maps of the first study are development cases: their long walks and predictions were seen while this was written.

**Question.** Does the fixed-map mixture predict when 90% of carriers have left, once walks are followed long enough to see it?

**Model.** The lattice, 300 K, 70 meV, 20 MV/m and width 8 are unchanged. Every site, the collector plane included, draws its energy from the same Gaussian. The collector is therefore a disordered plane, not a metal at one level. Its energies matter only through the final uphill hop. Carriers start on a uniformly chosen entrance site whatever its energy. This is supply without thermal selection. The contact weighting below shows what changes if maps with deep entrance sites receive more carriers.

**Follow-up.** 5000 ns, with checkpoints at 500, 1000, 2000, 4000 and 5000 ns. An arrival exactly at a checkpoint counts as collected. No walk is extended beyond 5000 ns.

| Arm | Film | Maps × walks | Map seeds | First walk seed |
|---|---|---:|---|---:|
| development | 10 and 16 nm, shared | 64 × 24 | 2400–2463 | 240000 |
| coupled | 10 and 16 nm, shared | 128 × 32 | 410000–410127 | 41000000 |
| separate 10 | 10 nm | 128 × 32 | 420000–420127 | 42000000 |
| separate 16 | 16 nm | 128 × 32 | 430000–430127 | 43000000 |

Walk seeds add 1000 × map index + walk index. Envelope draws start from 440000, resampling from 450000 and the sensitivity check from 460000, each plus a fixed offset per arm.

**Sample size.** 4096 walks per arm keep the half-width of the simultaneous band at or below 2.5 percentage points. That is below the 2.7 to 3.1 points of total standard error in the first study. Resampling the 64 development maps moves the 90th percentile by about 17% (10 nm) and 21% (16 nm), one standard deviation. 128 maps bring this to about 12% and 15%, so a shift between the two map sets below a factor of roughly 1.5 cannot be resolved.

**Primary check.** Conditional on the maps, repeat every arm 200,000 times by drawing survivors from the model law and following the same walks through the checkpoints. The 99.75% quantile of the largest standardized deviation over the five checkpoints sets the band of that arm. Four fresh arms give a simultaneous level of at least 99% whatever their dependence. Every point outside is flagged and stays in the tables. If one occurs, compare rates and survival with the second solver on those maps, then report the violation. Seeds are never exchanged. The development arms get their own 99% bands and do not count as evidence.

**Quantiles.** Average survival over maps at each time first, then solve for the time at which 10% remain. The mean of per-map 90th percentiles is a different quantity and is shown beside it. An empirical 90th percentile is given only if observed survival at 5000 ns is at or below 0.1. Otherwise it is right-censored at 5000 ns.

**Map weights.** Equal weights are primary. The second case weights each map by the sum of exp(−ε/kT) over its entrance sites, as if maps shared one contact in equilibrium. Injection within a map stays uniform.

**Thickness.** On shared trajectories a path cannot reach plane 16 before plane 10, so T16 ≥ T10 holds by construction. The sign of that contrast is no evidence. Only its size is reported, with resampled maps, beside the contrast between two separate sets of maps.

**Uncertainty.** Walks are redrawn within fixed maps for the path interval. Whole maps are redrawn for the map interval. 4000 repeats, 95% percentile intervals. A bound beyond 5000 ns is left blank. Fresh over development ratios of the model quantile use separate map draws on each side. An interval that excludes 1 means the development value did not transfer.

**Numerical limits.** Archived S(500) within 10⁻⁹ and restricted mean within 10⁻⁶ ns by the second solver. Survival plus absorbed fraction within 10⁻⁹ of 1. Survival nonnegative and never rising by more than 10⁻¹⁰. Survival at each solved quantile within 10⁻⁶ of its target by the second solver.

**What the band can miss.** The sensitivity table draws walks from a wrong law on the development maps: field 5% and 10% low, 295 K, half the collector rate and a reversed field. It reports how often the band notices.

**What would falsify the prediction.** A checkpoint outside its band that is not explained by a rate error, or an observed 90th percentile whose walk interval lies far from the model value on the same maps.

## Deviations

* 24 December 2026, after the run: the walks are now generated in one process instead of two, to limit load. Maps, seeds, sample sizes and saved numbers are unchanged.
* The band is computed for each arm at level 0.0025. The development arms use 0.01 each. This follows the text above and is written out here because the table lists both.
