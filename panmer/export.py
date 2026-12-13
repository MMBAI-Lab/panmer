# Authors: Pablo D. Dans, Fabiana Salazar and Marco Pasi
# Copyright (C) 2026 Dr Pablo D. Dans, DansLab, www.danslab.xyz
# SPDX-License-Identifier: MIT

"""Export: FASTA and CSV. Panmer outputs sequences only; structures, topologies and
force-field parameters are left to the user's own simulation tools."""
import csv
import io

from .analyze import gc_fraction, max_homopolymer, max_selfcomp


def oligo_rows(lib):
    a, rc = lib.alphabet, lib.alphabet.rc
    rows = []
    width = len(str(len(lib.cores)))
    for i, (core, oli) in enumerate(zip(lib.cores, lib.oligos), 1):
        rows.append(dict(id=f'panmer_{i:0{width}d}', watson=a.decode(oli), crick=a.decode(rc(oli)),
                         core=a.decode(core), length=len(oli),
                         gc_core=round(100 * gc_fraction(a, core), 1),
                         max_homopolymer=max_homopolymer(oli),
                         max_selfcomp=max_selfcomp(a, oli),
                         n_mod_pairs=sum(a.modified[x] for x in oli)))
    return rows


def to_fasta(lib, strands=('watson',)):
    out = []
    for r in oligo_rows(lib):
        for s in strands:
            tag = '' if strands == ('watson',) else f'_{s}'
            out.append(f'>{r["id"]}{tag}\n{r[s]}')
    return '\n'.join(out) + '\n'


def to_csv(lib):
    rows = oligo_rows(lib)
    buf = io.StringIO()
    w = csv.DictWriter(buf, fieldnames=list(rows[0]))
    w.writeheader()
    w.writerows(rows)
    return buf.getvalue()

