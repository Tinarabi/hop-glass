# From local escape rates to delay

## Device and clock

The square lattice has spacing 1 nm, eight sites around the periodic transverse direction and planes x = 0,…,L with L = 10 or 16 nm. A single positive elementary charge starts at a uniformly selected site on x = 0. No jump through the entrance is allowed. Stop on first landing at x = L. The collector sites have random energies, so injection and collection geometry can contribute to the observed distribution.

Draw independent Gaussian energies ε at zero mean and a specified standard deviation for each site. Freeze them for every trajectory within a map. For E = +0.020 V/nm along x, energy in eV and lengths in nm, use

$$
\Delta U = \epsilon_j-\epsilon_i-E\Delta x, \qquad
w_{ij}=w_0 \exp[-\max(0,\Delta U)/(k_BT)].
$$

Here kB = 8.61733×10⁻⁵ eV/K and w₀ = 1 ns⁻¹ includes the attempt rate and the common nearest-neighbor factor exp(−2a/ξ). A wrapped transverse hop has zero longitudinal displacement. This dilute model excludes carrier interactions, site filling, Coulomb correlations and contact chemistry.

Independent exponential hazards give survival exp(−Wt) for total escape rate W. Draw −log(U)/W and independently choose the event from weights w/W. A zero total freezes the path. Explicitly fail on underflow or a stalled clock. Seed each map with NumPy generator seed 2400 + map index and each walk with Python Random seed 240000 + 1000 × map index + path index. Reuse random streams across scenarios for paired comparisons. Only maps within a condition are independent sampling clusters.

## Reading the evidence

At each cutoff estimate survival from the fraction still inside, including every trajectory in the denominator. The quantile is the first time the full empirical CDF reaches the specified probability. A blank percentile has not been reached. The observed longest dwell may itself be censored, as flagged in arrivals.csv. Its ensemble median appears only at the full horizon and is a lower bound for unfinished walks. The detailed trace is the first 300 K, 70 meV trajectory on the first map. It is an illustration, never an estimator of a typical path.

For the figure hold collected positions at L. Finite differences of mean displacement give interval-average drift in nm/ns plotted at the right edge, starting with the interval from injection to 1 ns. Multiplying by q/L gives a parallel-plate induced current proxy per injected particle. Signed fluctuations can reverse over short intervals. The survival staircase samples fixed times and quantiles use unbinned arrival times.

Use sample standard deviation of per-map censored fractions divided by √(map count) for the standard error. Zero empirical error at the boundary gives no guarantee that a larger ensemble has no survivors. At 300 K and 70 meV the 500 ns surviving fraction rises from 26.0% with eight maps to 35.9% with sixteen. Doubling observation from 250 to 500 ns reveals the previously hidden median. At 220 K and 70 meV even the longer observation ends with 79.9% still inside. At 300 K and 40 meV the median increases from 49.48 to 94.20 ns when L changes from 10 to 16 nm. Strong sample dependence and finite horizons preclude a universal dispersive exponent.

## Independent tests

At zero field, closing the collector makes reverse links available. Their rate ratios should equal exp[−(εⱼ−εᵢ)/kBT]. Maximum relative error on a 5 × 7 map was 2.22×10⁻¹⁶ against a 10⁻¹⁰ roundoff allowance. Reversing the field flips drift in an unbounded homogeneous walk.

Four independent directional Poisson clocks of unit rate produce mean squared displacement 4t nm² with time in ns. In 5000 unwrapped walks at 5 ns the measured mean was 19.9788 ± 0.2904 nm² (one standard error), against 20 nm². For rates 1 and 3 ns⁻¹, 20000 draws gave branch frequency 0.74755 against 0.75 and survival at 0.25 ns of 0.36560 against exp(−1). Five standard errors allow for Monte Carlo fluctuations in each seeded check.

## Survival from an independent generator

The [fixed design](design.md) specifies budgets and acceptance before the larger run. Compare 10 and 16 nm films at the same 300 K, 70 meV and 20 MV/m. Each map is shared through the shorter collector plane. The same random stream drives both walks, so every path through the long film must reach the short exit first. This yields a paired check without pooling different thicknesses.

For the transient sites only, set Uᵢ = εᵢ − 0.020 xᵢ in eV with xᵢ in nm. Visit each positive longitudinal and transverse bond once, wrapping only across the width. Put exp[−max(Uⱼ−Uᵢ,0)/(kBT)] ns⁻¹ in Qᵢⱼ and the rate for the opposite energy difference in Qⱼᵢ. Keep the final forward rate in a separate vector rᵢ, since the collector has no outgoing bonds. The diagonal is minus all exit rates, including rᵢ. Thus Q1 = −r. Omitting r would create a closed film with survival stuck at one. [generator.py](generator.py) builds this matrix without the walk's graph or rate functions.

The initial row p₀ assigns 1/8 to each injection site. Probability balance gives p′ = pQ and hence S(t) = p₀ exp(Qt) 1. Its derivative −p(t)r cannot be positive. The restricted mean E[min(T,τ)] equals the integral of S from 0 to τ, even when arrivals after τ are unknown. Append a column of ones and a bottom row of zeros to Q. The extra coordinate then accumulates this integral in ns. For each 5 ns interval, exponentiate the augmented matrix A via

    exp(5 A) = exp(−20) Σₖ 20ᵏ (I + A/4)ᵏ / k!

because the total rate cannot exceed 4 ns⁻¹. Use terms 0–80. The omitted Poisson mass at mean 20 is below 10⁻²³. This is a numerical evaluation of the exact finite-state law, conditional on the specified lattice and rates. In a flat two-plane transient region with zero field, symmetry cancels transverse jumps. The reduced generator has rows (−1,1) and (1,−2) per ns. Its positive decay rates a,b = (3∓√5)/2 give S(t) = [b exp(−at) − a exp(−bt)]/(b−a). The survival and integral errors were below 3×10⁻¹⁷ and 9×10⁻¹⁴ ns on the 5 ns grid.

### Two distinct uncertainties

For M independently sampled maps, n = 24 walks per map and exact survival pᵢ on map i, the conditional path variance of the pooled fraction is Σ pᵢ(1−pᵢ)/(M² n). Estimate variance from drawing maps as sample variance of pᵢ divided by M. Their sum estimates the unconditional variance by total variance. The older estimate from empirical fractions by map is a different finite-sample estimator. The displayed pointwise band uses only ±2 conditional standard errors around path fractions clipped to [0,1]. It is descriptive, especially near the boundaries. The paired thickness difference uses pᵢ(long) − pᵢ(short) in the same variance calculation since the path difference is a Bernoulli event under the common prefix.

The exact conditional survivor-count distribution follows by convolving the factors (1−pᵢ, pᵢ) n times per map. Compare the observed count to twice the smaller inclusive tail, capped at one. Across the four held-out endpoints the smallest value was 0.1471, above the 0.0025 alarm threshold. For the simultaneous curve check set x = log(2 × 202 / 0.01), h = x/(3Mn) and v equal to conditional path variance. Inverting Bernstein's two-sided inequality for bounded independent indicators gives a deviation limit h + √(h² + 2xv). A union bound covers two lengths and 101 times without assuming independence between times or lengths. No held-out point exceeded that limit. These checks address consistency of two implementations on shared model assumptions.

| Film | Maps | Sampled at 500 ns | Exact on maps | Path SE (points) | Map SE (points) | Total SE (points) |
|---|---|---:|---:|---:|---:|---:|
| 10 nm | first 16 | 35.94% | 35.05% | 2.17 | 5.59 | 5.99 |
| 10 nm | first 32 | 36.98% | 35.78% | 1.50 | 4.31 | 4.56 |
| 10 nm | all 64 | 38.02% | 37.14% | 1.08 | 2.91 | 3.11 |
| 10 nm | held-out 48 | 38.72% | 37.83% | 1.25 | 3.44 | 3.66 |
| 16 nm | all 64 | 68.36% | 66.50% | 1.09 | 2.52 | 2.74 |
| 16 nm | held-out 48 | 68.58% | 66.72% | 1.25 | 2.97 | 3.23 |

The larger sample meets the 4-point SE goal at each thickness. In the 64 paired maps, the exact difference at 500 ns was 29.37 points, with a map SE of 2.43 points. The exact value has no path error. The sampled difference was 30.34 points, with a path SE of 1.05 and a combined SE of 2.65 points. At 250 ns the corresponding difference was 27.37 points. The held-out 48 maps exclude the original 16. The first 32 and all 64 include part or all of that holdout, so their results are dependent. The 16 nm case uses the same generator seeds with a larger lattice.

At 10 nm over all 64 maps, the sampled restricted mean rose from 204.37 to 325.04 ns when the horizon doubled. The corresponding generator integrals were 205.00 and 323.84 ns. The 90th percentile remained unresolved at either thickness. Blank quantiles in the [summary](survival/summary.csv) are unobserved, with all censored walks retained in the denominator. The [interactive example](survival/index.html) selects a median restricted-time trajectory and a maximally censored wait from the complete 10 nm set. The latter stayed at its injection site throughout. Six of the 1,536 walks at 10 nm did so, on two of the 64 maps, and the replay shows the first. Their exit times are unknown. Six censored walks cannot establish an asymptotic tail.

## The slowest tenth

[tail-design.md](tail-design.md) lists the maps, seeds and limits. [tail.py](tail.py) holds the calculation.

Rates between two film sites obey πᵢQᵢⱼ = πⱼQⱼᵢ with πᵢ = exp(−Uᵢ/kBT). Rescaling by √π therefore makes Q symmetric. Its eigenvalues −rₖ give each map's survival as S(t) = Σₖ aₖ exp(−rₖt), the restricted mean as Σₖ aₖ(1 − exp(−rₖt))/rₖ and the absorbed fraction from the collector rates. No time stepping is needed, so 5000 ns costs as much as 500 ns.

For map weights wₘ the ensemble survival is Σₘ wₘSₘ(t). The 90th percentile is the time at which this sum equals 0.1. Averaging the maps' own percentiles answers another question. Take two maps with single escape rates 1 and w ≪ 1 per ns. The mixture reaches 0.1 at ln(5)/w, the mean of the two percentiles is ln(10)(1 + 1/w)/2. With weights 1:9 the mixture value moves to ln(9)/w.

The collector plane draws its site energies from the same Gaussian as the film. Injection is uniform over the eight entrance sites. The contact weighting multiplies each map by Σ exp(−ε/kBT) over its entrance sites but keeps injection inside the map uniform. It is a sensitivity case, not a contact model.

The band treats the maps as fixed. Repeats of the whole arm are drawn from the model law, following the same walks through all checkpoints, and the band is set by the largest standardized deviation. It tests whether walks and generator agree on these maps. It says nothing about other maps, and both sides share the lattice, the rates and the normal draws. [reference.py](reference.py) lists outgoing rates site by site and steps the survival of each start site backward. It imports neither the walk nor the spectral solver.

At 5000 ns between 2.5% and 7.9% of the fresh walks were still inside. They stay in every denominator. Their arrival times are unknown, and nothing here fixes the shape of the tail beyond the horizon. The model curve after 5000 ns is extrapolation.

## New conditions

[transfer-design.md](transfer-design.md) lists the maps, seeds and limits. [transfer.py](transfer.py) holds the calculation.

Each site starts from a uniform number u. The Gaussian energy is σΦ⁻¹(u). The Laplace energy is −(σ/√2) sgn(u − ½) ln(1 − 2|u − ½|). Both have mean zero and standard deviation σ = 70 meV, and the ranking of the sites is the same. Beyond three standard deviations on the deep side lie 0.135% of Gaussian and ½exp(−3√2) = 0.718% of Laplace sites.

The factors in the article divide the model quantile of the new condition by the quantile of the same sites with Gaussian disorder at 300 K. Both are recomputed on each of 4000 redraws of the 128 maps, always drawing a map together with its partner. The intervals describe these laws at this size. They do not cover the choice of lattice or rates.

The control judges the walks by a band drawn from the matched Gaussian 300 K maps. It rejects them at all 20 checkpoints. They lie 3.7 to 20.6 points from the old curve and 1.6 to 18.7 points outside its band. A band that cannot reject a wrong condition would make the agreement empty.

The second solver rebuilds the energies with its own transform and steps the survival backward. Largest differences are 3.6 × 10⁻¹² in arm survival and 2.7 × 10⁻¹² at the quantiles, against limits of 10⁻⁹ and 10⁻⁶.

An isolated site of depth d below level neighbours has escape rate w₀e^{−d/kT}(e^{δ/kT} + 2 + e^{−δ/kT}), where δ = 20 meV is the field energy over one plane, as long as d exceeds δ. For d = 210 meV at 300 K the mean wait is 729 ns.

[swap.py](swap.py) was added after the design. It exchanges the sites whose Laplace energy lies below −210 meV between each Laplace landscape of the study and its Gaussian partner, collector plane included. With only those sites taken from the Laplace map, the Gaussian p90 at 16 nm goes from 3354 to 32,490 ns. With only those sites made Gaussian, the Laplace p90 goes from 28,657 to 4162 ns. No walks were run on exchanged maps.
