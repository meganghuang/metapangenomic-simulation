# metapangenomic-simulation

A small, self-contained simulation supporting a course proposal on using
**aligned pangenome references for strain-level shotgun metagenomics**.

It asks one question: when a species is represented three different ways, which
representation still recovers the true relationships between its strains, and
what does that cost?

## What is simulated

`src/simulate.py` builds an ancestral genome from discrete blocks ("genes") and
evolves it down a random **ultrametric** tree, so total divergence stays at
species level however densely the species is sampled. Along every branch it
applies nucleotide substitutions, short indels inside blocks, loss of accessory
blocks, and gain of accessory blocks from a pool (a stand-in for horizontal
transfer). Core blocks are never lost. One accessory block, `accR`, is the focal
"resistance gene": it is seeded in the root and then lost stochastically, so
only some strains carry it.

The true tree and the true block content of every strain are known, which is
what makes scoring possible.

## The three routes compared

| route | what it looks at | stands in for |
|---|---|---|
| `marker` | 10 universal core blocks, aligned and concatenated | marker-gene profiling (mOTUs, MetaPhlAn) |
| `presence` | all block families, as a binary presence/absence matrix | gene-level metapangenome profiling (PanPhlAn) |
| `aligned` | all block families, aligned base by base into one supermatrix | the proposed aligned pangenome reference |

Block families are **discovered from sequence** by k-mer clustering, not read off
the simulator's labels. Alignment uses FAMSA (via `pyfamsa`); trees are built by
neighbour joining and scored against the truth with the normalised
Robinson-Foulds distance (0 = exactly right).

## Results

Normalised Robinson-Foulds distance from the true tree (lower is better):

| strains | marker genes | gene presence/absence | aligned pangenome |
|---:|---:|---:|---:|
| 8 | 0.000 | 0.400 | 0.000 |
| 16 | 0.077 | 0.692 | 0.000 |
| 32 | 0.103 | 0.655 | 0.000 |
| 64 | 0.262 | 0.803 | 0.049 |
| 128 | 0.328 | 0.872 | 0.144 |

Wall-clock seconds:

| strains | marker genes | gene presence/absence | aligned pangenome |
|---:|---:|---:|---:|
| 8 | 2.8 | 0.4 | 8.6 |
| 16 | 3.1 | 0.9 | 11.0 |
| 32 | 3.7 | 1.9 | 14.7 |
| 64 | 4.1 | 3.3 | 17.4 |
| 128 | 5.4 | 7.4 | 26.4 |

![tree accuracy](figures/accuracy.png)

![cost](figures/cost.png)

Two things to read off these. The gene presence/absence route never recovers the
tree and gets worse as strains accumulate, because accessory content turns over
faster than the species diverges. The marker route is accurate while the species
is sparsely sampled and degrades steadily once it is not: 10 core genes stop
containing enough signal to separate 128 close relatives. The aligned route is
exact up to 32 strains and degrades slowest.

### The focal accessory gene

From `results/accessory.csv`. The marker route cannot address `accR` at all,
because it is not in the marker set. The presence/absence route identifies its
carriers correctly (F1 = 1.0 at every size) but reports zero sites of variation
inside the gene, by construction. The aligned route identifies the same carriers
*and* recovers every polymorphic site within the gene — 18, 0, 9, 10 and 18
sites at n = 8, 16, 32, 64 and 128. The zero at n = 16 is not a failure: only
one strain happened to carry the gene at that size, so there was nothing to be
polymorphic.

## What this is not

- **These are not the real tools.** PanMAN, TWILIGHT and Panmap are not run
  here. The three routes are the smallest implementations that preserve what
  each approach does and does not look at.
- **The timings are not a benchmark.** They compare three short Python
  implementations, not PanMAN against Roary. They are informative about the
  *shape* of the cost — the aligned route is several times more expensive and
  the gap widens with strain count — and about nothing else. The absolute
  numbers should not be quoted.
- **The marker route here is generous.** It uses 10 of 25 core blocks, roughly
  30% of the simulated genome. Real marker-gene profiling uses on the order of
  0.3% of a genome. It still loses the tree as strains accumulate.
- **No rearrangements are simulated.** Blocks keep their identity and never
  invert or translocate, so the hardest part of real bacterial pangenome
  construction is absent by design.
- **Reads are not simulated.** The comparison is between representations of a
  species, not between read-mapping pipelines; sequencing depth and error are
  out of scope.

## Reproducing

```bash
pip install numpy pandas matplotlib pyfamsa dendropy
python src/run_benchmark.py     # writes results/benchmark.csv, results/accessory.csv
python src/make_figures.py      # writes results/accuracy.png, results/cost.png
```

Everything is driven by one seed (`SEED = 20260101` in `run_benchmark.py`), so no
data files need to be stored. The full run takes about two minutes on 20 cores.

## Repository layout

```
src/simulate.py       genome and tree simulator
src/methods.py        the three reconstruction routes
src/run_benchmark.py  driver; writes the result tables
src/make_figures.py   accuracy and cost figures
results/              benchmark.csv, accessory.csv
figures/              the two simulation figures plus the explanatory diagrams
                      used in the talk (the diagrams were produced
                      interactively and are not regenerated by src/)
```
