# Panmer

**Pan-** (all) + **-mer**: Panmer designs libraries of equal-length oligonucleotides that
together cover **every k-mer** of an alphabet on both strands. The libraries are built for
molecular dynamics. They can include modified bases from
[modXNA](https://modxna.chpc.utah.edu/), so they can be simulated directly with AMBER-modXNA.

Web app (in preparation): <https://danslab.xyz/panmer>

Panmer turns the design procedure behind two Ascona B-DNA Consortium libraries into a
general tool:
[miniABC](https://doi.org/10.1093/nar/gkz905) (13 × 18-mers covering the 136
tetranucleotides) and [hexABC](https://doi.org/10.1038/s41467-026-74390-5) (190 × 20-mers
covering the 2080 hexanucleotides).

## What it does

- **Design.** Panmer builds a reverse-complement-complete master sequence (the
  [Orenstein & Shamir 2013](https://doi.org/10.1093/bioinformatics/btt230) algorithm) and
  tiles it into cores of fixed length. Each core is flanked by a clamp (`GC…GC` by default).
- **Two strategies.** *Single master*: one reverse-complement-complete master cut into
  overlapping cores. *Segments*: the master is cut at its repeated windows into independent
  walks, which simulated annealing recombines — this reaches the absolute minimum number of
  oligos. For k=6 with 16-bp cores it gives **190 oligos in ~31 segments with 10 redundant
  windows: exactly the deposited hexABC figures**, which a single master cannot produce.
- **Hard constraints.** GC range, homopolymer run and self-complementary stretch, enforced on
  every oligo.
- **Replica mode.** Given a reference library, Panmer builds an equivalent one that places
  every k-mer in a *different* helical position — an independent replica for MD.
- **Two lower bounds.** Panmer reports both bounds on the number of oligos:
  - the independent-fragment bound, ⌈N_k/σ⌉;
  - the single-master tiling bound, ⌈L\*_k/σ⌉.

  Here σ = core − k + 1 is the number of k-mer windows per core. For miniABC the two bounds
  coincide (13, 13). For hexamers they differ (190 vs 195).
- **General alphabets.** An alphabet is any symbol set with a complementarity involution
  π (π∘π = id). π may have fixed points, i.e. self-complementary letters.
- **Modified bases.** Each modification always sits opposite its canonical partner:
  A\*–T (or A\*–U in RNA), C\*–G, G\*–C, T\*–A and U\*–A. An optional cap `max_mods` limits
  the number of modified base pairs per k-mer.
- **Analysis.** Paste an existing library to get:
  - coverage, missing classes and redundancy;
  - the positional class of every k-mer;
  - GC content, homopolymer runs and self-complementary stretches.

### Units

Following Orenstein & Shamir, a sequence's length is counted in **k-mers**: a sequence of
*t* k-mers has *t + k − 1* nucleotides. Panmer reports both (`master_kmers`, `master_nt`).

### Notation for modified bases

Sequences are written 5'→3' on one strand:

| token | meaning |
|---|---|
| `A`, `C`, `G`, `T`/`U` | canonical base pair |
| `[M6A]` | M6A on this strand, canonical partner (T/U) on the other |
| `{M6A}` | canonical partner on this strand, M6A on the other |

The reverse complement swaps `[X]` ↔ `{X}`. For example, `GC[M6A]T{8OG}AGC` has the
reverse complement `GCT[8OG]A{M6A}GC`.

## Installation

Python ≥ 3.10, no dependencies.

```bash
pip install git+https://github.com/MMBAI-Lab/panmer.git
```

## Command line

```bash
# miniABC-like library: tetranucleotides, 14-bp cores, GC clamps
panmer design -k 4 --core 14 --format fasta

# how big would a library with modifications be? (no design, instant)
panmer estimate -k 4 --core 14 --mods M6A,M5C,8OG --max-mods 1

# design it and export the modXNA build script + AMBER residue sequences
panmer design -k 4 --core 14 --mods M6A,M5C,8OG --max-mods 1 --format modxna

# analyse an existing library (FASTA or one oligo per line)
panmer analyze -k 4 --clamp GC my_library.fasta

# minimal hexamer library: 190 oligos, not the 195 a single master needs
panmer design -k 6 --core 16 --segments

# a replica of miniABC with no k-mer in its original helical position,
# and no self-complementary stretch longer than 4 bp
panmer design -k 4 --core 14 --replica-of miniABC.fasta \
    --max-selfcomp 4 --max-run 4 --gc-min 20 --gc-max 80 --effort 2
```

Formats: `fasta`, `csv`, `json`, `modxna`. Design is deterministic for a given `--seed`.

## Python

```python
from panmer import DNA, design, analyze, modxna

lib = design(DNA, k=4, core=14, clamp='GC', seed=0)
lib.stats          # n_oligos=13, master_kmers=142, redundancy=7, bounds={...}

alpha = modxna('DNA', ['M6A', 'M5C'])
lib = design(alpha, k=4, core=14, max_mods=1)
analyze(alpha, [alpha.decode(o) for o in lib.oligos], k=4, max_mods=1)['missing']  # 0
```

## How large can a library be?

The number of classes grows as Σ_{j≤m} C(k,j)·4^{k−j}·(2M)^j, where M is the number of
modified bases and m is `max_mods`. The table gives the largest M that keeps the library
under **2000 oligos** (in parentheses: under 200).

| k | core 14 | core 16 | core 18 | core 20 | core 22 |
|---|---|---|---|---|---|
| **≤1 modification per k-mer** | | | | | |
| 3 | all | all | all | all | all |
| 4 | 85 (8) | 101 (9) | 116 (11) | 132 (12) | 147 (14) |
| 5 | 15 (1) | 18 (1) | 21 (1) | 24 (2) | 27 (2) |
| 6 | 2 (—) | 3 (0) | 3 (0) | 4 (0) | 5 (0) |
| **≤2 modifications per k-mer** | | | | | |
| 3 | 30 (8) | 33 (9) | 35 (10) | 37 (11) | 39 (11) |
| 4 | 10 (2) | 10 (2) | 11 (3) | 12 (3) | 13 (3) |
| 5 | 3 (0) | 3 (0) | 4 (0) | 4 (1) | 4 (1) |

Notes on the table:

- "all" means the whole modXNA catalogue fits.
- 0 means only canonical bases fit. "—" means not even the canonical library fits.
- The table is generated by `src/viabilidad_modificaciones.py`.

## modXNA catalogue

`panmer/data/modxna_bases.json` is a snapshot of the A, C, G, T and U base modifications in
the [modXNA catalogue](https://modxna.chpc.utah.edu/catalog/). By default the presets leave
out two kinds of entry, which can be included with `include_protected=True` and
`include_duplicates=True`:

- **Protected phosphoramidites (`-CE`).** These carry synthesis protecting groups, which are
  not present in a deprotected oligo.
- **Duplicates.** Entries whose structure is identical to another entry.

With these exclusions there are 108 DNA modifications and 174 RNA modifications.
`data/modxna_catalog_review.csv` lists the catalogue issues found.

The modXNA export writes the triplet `BACKBONE SUGAR BASE` (e.g. `DPO DC2 M6A`). Panmer only
ever changes the base, so the backbone and sugar fragments are always the canonical DNA
(`DPO DC2`) or RNA (`RPO RC3`) ones, and the residue is named after the base fragment. The GC
clamp keeps every terminal residue canonical.

## Development

```bash
python3 -m venv .venv && .venv/bin/pip install pytest
.venv/bin/python -m pytest              # 51 tests, < 10 s
scripts/build_web.sh                    # self-hosted Pyodide + panmer.zip into web/
```

The tests reproduce the following:

- the O&S optimal master lengths: 142 k-mers for k=4, 2140 for k=6 and 33262 for k=8;
- the published miniABC library, which tiles from its 146-nt master;
- the deposited hexABC library: 2090 windows, 10 redundant, the segment engine independently
  reaching the same 190 oligos, and its exact decomposition into 30 overlap chains (CP-SAT);
- the closed-form class counts, checked against brute force on alphabets with and without
  fixed points and modifications.

Repository layout:

| path | content |
|---|---|
| `panmer/` | the package: `alphabet`, `kmers`, `design`, `fragments`, `analyze`, `export`, `api`, `cli` |
| `tests/` | pytest suite |
| `web/` | static front end. Python runs in the browser via Pyodide, so no data leave the user's machine. |
| `data/` | published libraries (miniABC, hexABC), the modXNA catalogue and derived tables |
| `src/` | research scripts, including the CP-SAT minimum path cover of hexABC |

## Status

Version 0.2.0 includes both design strategies (single master and segments), hard
constraints, replica mode, analysis, estimates and the FASTA/CSV/modXNA exports.

## Citation

A manuscript is in preparation. Until then, please cite:

- Orenstein & Shamir, *Bioinformatics* 29:i71 (2013), doi:10.1093/bioinformatics/btt230
- Dans et al., *Nucleic Acids Res.* 47:11090 (2019), doi:10.1093/nar/gkz905
- Battistini et al., *Nat. Commun.* (2026), doi:10.1038/s41467-026-74390-5

## License

Code: [MIT](LICENSE). Libraries generated with Panmer: [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
