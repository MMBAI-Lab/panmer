# Changelog

## 1.0.3 (2026-12-17)

No change to the engine. The app, the README and CITATION.cff cite the preprint that
describes Panmer (doi:10.5281/zenodo.25333894).

## 1.0.2 (2026-12-14)

No change to the engine. The version number in the code and in the app matches the
archived release, and the app cites the Zenodo DOI.

## 1.0.1 (2026-12-14)

Same code as 1.0.0. First release archived at Zenodo.

## 1.0.0 (2026-12-13)

First public release, and the version described in the manuscript.

- Design of k-mer covering libraries by tiling a single reverse-complement-complete master
  or by the segment search, which reaches the counting bound for k=4 (13 oligomers) and for
  k=6 with 16-bp cores (190 oligomers).
- Both lower bounds on the number of oligomers reported next to every result.
- Hard sequence constraints: GC range, homopolymer run and self-complementary stretch.
- Replica mode: an equivalent library with every k-mer in a different positional class.
- Canonical DNA and RNA, and the modified bases of the modXNA catalogue with a cap on
  modifications per k-mer.
- Analysis of existing libraries, size estimates, and FASTA, CSV and JSON export.
- Reproducible runs: the seed and every parameter are carried in the page address.
