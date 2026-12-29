# One deep site holds up the whole film

Simulated study. When have 90% of the carriers left a disordered film, and what decides it?

**The setting.** A charge carrier hops through a film with random site energies. We simulated two sets of 128 films, 16 nm thick, at 300 K. Their energy laws both have mean zero and standard deviation 70 meV. The Laplace law gives more very deep sites than the Gaussian law.

**The result.** In the model, 90% of the carriers have left the Gaussian films after 3,354 ns and the Laplace films after 28,657 ns, 8.5 times as long (95% interval 5.5 to 13.4). Exchanging only the sites deeper than 210 meV, 0.9 per film on average, moves nearly all of that change.

![Carriers still inside against time for Gaussian and Laplace films](figures/a08-survival.svg)

*Carriers still inside. Grey: model, Gaussian disorder. Orange: model, Laplace disorder, dotted where no walk was followed. Dots: 4,096 simulated walks.*

**Why the model can be believed up to 5,000 ns.** Two new conditions, the times of comparison and the allowed gap were fixed before the walks were run. All 20 of 20 comparisons fell inside the band. Compared with a model for the wrong conditions, the same walks fell outside at all 20.

**Where it stops.** The value 28,657 ns lies beyond the longest walk, so it is a prediction and was not observed. Walks and model share the same sites and hop rates. No real film was measured. The films are two-dimensional and hold one carrier at a time.

**Worth remembering.** A colder Gaussian film and the Laplace film have nearly the same median time, 1,309 and 1,268 ns. Their slowest tenths differ by a factor of 3.8.
