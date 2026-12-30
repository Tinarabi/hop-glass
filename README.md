**Charge transport** · [Article](article.md) · [PDF](report/article.pdf) · [Figure data](report/data/) · [Download ZIP](https://github.com/Tinarabi/hop-glass/archive/refs/heads/main.zip)

# The last carriers in a disordered film

Two energy distributions share a mean and variance. Rare deep sites change how long charge remains in the film.

![Carriers still inside a simulated film against time, Gaussian against Laplace disorder. The Laplace curve falls much later, dotted beyond the walks](report/figures/a08-survival.png)

> **Try it yourself** · Extract the [ZIP](https://github.com/Tinarabi/hop-glass/archive/refs/heads/main.zip) and open `report/experiment.html` in a browser. Compare the survival curves at the end of the simulated walks. Follow the dotted extension to see where the model takes over.

[Check the results](#check-the-results) · [Full report](report/report.pdf)

## What the experiment shows

Two sets of simulated films draw site energies from laws with the same mean and standard deviation. At 16 nm and 300 K the model puts the time for 90% of carriers to leave at 3.4 µs for the Gaussian law and about 29 µs for the Laplace law. The difference comes from very deep sites, 0.9 per film on average.

- The model agrees with 4,096 random walks per condition at **20 of 20** points that were fixed in advance.
- The walks stop at 5 µs. The value of 29 µs is a prediction beyond them (95% interval 16 to 51 µs for other films of the same kind).
- Everything is simulated. No real film was measured.

[![The live experiment: 128 films drawn as blocks of columns, with lights on the sites where carriers sit](report/figures/experiment.jpg)](report/experiment.html)

**[Play with it](report/experiment.html)** · [read the article](article.md) · [technical report (PDF)](report/report.pdf) · [one-page summary (PDF)](report/summary.pdf) · [slides (PDF)](report/slides.pdf) · [all figures and data](report/README.md)

*Download `experiment.html` and open it. It needs no server and no network.*

## The idea in one picture

![A tilted row of energy levels with one level far below the rest](report/figures/a02-idea.png)

Hops downhill are quick. Hops uphill wait for a kick of heat, and at 300 K another 60 meV makes them about ten times rarer. A carrier that falls into a very deep site stays there for a long time.

## Is it really the deep sites?

![Model times for four sets of films, with and without the deep sites](report/figures/a14-exchange.png)

The two sets of films share the ranking of their sites, so the deep ones can be exchanged and everything else left alone. In the model the delay moves with them: from 3,354 to 32,490 ns when the Gaussian films receive the deep sites, and from 28,657 to 4,162 ns when they are levelled in the others.

## Check the results

Use Python 3.13 from the repository root. Create a separate environment for the [pinned packages](requirements.txt). The interactive experiment runs without Python.

```bash
python -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
export OPENBLAS_NUM_THREADS=1
python report/quoted.py --check
python -m unittest -q
```

<details>
<summary>Windows Command Prompt</summary>

```bat
python -m venv .venv
.venv\Scripts\activate.bat
python -m pip install -r requirements.txt
set OPENBLAS_NUM_THREADS=1
set PYTHONUTF8=1
python report/quoted.py --check
python -m unittest -q
```

</details>

On Windows with Python 3.13, the reported values matched the saved results. **56 of 56 tests passed.**

## Reproduce the analysis

Run these commands in a fresh copy to keep the saved outputs intact. The original simulation environment used Linux and Python 3.14.

```sh
python study.py --quick      # a small example, open quick/index.html
python transfer.py           # the main test
python swap.py               # the exchange of deep sites
```

To try your own film, add its length in nm, temperature in K and disorder in meV to `CASES` in `study.py`.

## Repository guide

| Path | Content |
|---|---|
| `hops.py`, `generator.py`, `tail.py` | the walk, the rate matrix, the survival curves |
| `transfer.py`, `swap.py`, `reference.py` | the main test, the exchange, a separately written solver |
| `transfer/`, `tail/`, `survival/`, `study/` | saved results, every walk included |
| `transfer-design.md`, `tail-design.md`, `design.md` | what was fixed before each run |
| `report/` | documents, figures, tables, live experiment |
| [`NOTES.md`](NOTES.md), [`methods.md`](methods.md) | detailed notes on all three studies, derivations and checks |

## Limits

The two calculations share the same sites and hop rates, so their agreement checks a calculation and not a material. The films are two-dimensional, hold one carrier at a time and give neighbouring sites unrelated energies. Three of the four new 90% marks lie beyond the walks.
