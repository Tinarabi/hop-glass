# Data behind the figures

Each file holds the values drawn in the figure with the same number. A calm article figure, named aNN, shares the table or the drawing of report figure NN. Everything is simulated. Times are in ns and energies in meV. `report/figures.py` writes all files from the saved results.

| File | One row is | Columns |
|---|---|---|
| `04-two-laws.csv` | one energy | probability per meV under each law |
| `06-one-walk.csv` | one site of one film | plane, row, energy, time that the walk spent there |
| `08-survival.csv` | one film and time | kind of row (`curve` or `walks`), walks inside, model, limits of the band, model for the wrong conditions, all in percent |
| `09-twenty-comparisons.csv` | one comparison | walks minus model, limits of the band, walks minus the wrong model, in percentage points |
| `10-median-and-tail.csv` | one film and level | model value with its 95% interval over redrawn films, and the walks where they reached it |
| `11-ratios.csv` | one condition | 90th percentile relative to the matched Gaussian films, with 95% interval |
| `12-early-lead.csv` | one time | share inside the Laplace films minus that inside the Gaussian films, percentage points |
| `14-exchange.csv` | one set of films | model median and 90th percentile |
| `15-single-films.csv` | one film | its deepest site and its own 90th percentile. **Made for this report** with the study's model |
| `16-window.csv` | one observation time | the 90th percentile with unfinished walks dropped, and with them counted. **Made for this report** from the saved walks, 10 nm at 270 K |
| `17-band-power.csv` | one wrong law and thickness | repeats in which the band of the first test raised a flag, percent |

The calm figure `a08-survival` also draws the two 16 nm model curves to later times than the saved ones. `figures.py` evaluates them again with the study's model. **Made for this report.** Its walk dots are the `walks` rows of `08-survival.csv`. The dashed line in `15-single-films` is the formula for one isolated site.

`01-story`, `02-idea`, `03-waiting`, `05-routes`, `07-test`, `13-swap`, `18-beyond` and `19-map` are drawings and have no data. Their `.excalidraw` files open at excalidraw.com.

The full results of the study are in [`transfer/`](../../transfer/) and [`tail/`](../../tail/): every walk, every comparison and every percentile.
