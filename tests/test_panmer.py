# Authors: Pablo D. Dans, Fabiana Salazar and Marco Pasi
# Copyright (C) 2026 Dr Pablo D. Dans, DansLab, www.danslab.xyz
# SPDX-License-Identifier: MIT

import csv
import itertools
import json
import os

import pytest

from panmer import DNA, analyze, counts, custom, design, modxna, with_mods
from panmer.api import call
from panmer.design import augmented_edges, check_graph
from panmer.kmers import canonical_class, enumerate_kmers

HERE = os.path.dirname(__file__)
DATA = os.path.join(HERE, '..', 'data')

MINIABC_MASTER = ('AATAAGTACCAGGAGGGCCGGGTGGCATGAAGCGACCGAATGTAATTGGGGACACTACGCGGATCGAGAAACAGCTCTGC'
                  'ATCGTATATCAGTCTTGCGCCTAGCCGTCACAACCTTTGAGTTCCATAGCACGTTAGATTAAAATT')
MINIABC_ORDER = [(2, 0), (8, 0), (12, 0), (7, 0), (5, 0), (10, 0), (3, 0),
                 (11, 1), (4, 1), (13, 1), (6, 1), (1, 1), (9, 0)]


def read_csv(name):
    with open(os.path.join(DATA, name)) as f:
        return list(csv.DictReader(f))


def brute(alpha, k, m=None):
    W = [w for w in itertools.product(range(len(alpha)), repeat=k)
         if m is None or sum(alpha.modified[x] for x in w) <= m]
    pal = sum(w == alpha.rc(w) for w in W)
    return len(W), pal, len({canonical_class(alpha, w) for w in W})


# ---------------------------------------------------------------- counting

@pytest.mark.parametrize('k,n', [(3, 32), (4, 136), (5, 512), (6, 2080), (8, 32896)])
def test_dna_class_counts(k, n):
    assert counts(DNA, k)[2] == n


SELF = custom('self', {'A': 'T', 'T': 'A', 'C': 'G', 'G': 'C', 'X': 'X'})
# two self-complementary letters: the case where |Pi_k| needs the |Fix(pi)| factor and not
# just a non-emptiness test (k=3 gives 12 palindromes, not 6)
SELF2 = custom('self2', {'A': 'T', 'T': 'A', 'C': 'G', 'G': 'C', 'X': 'X', 'Y': 'Y'})
MOD2 = with_mods('DNA', [('M6A', 'A'), ('M5C', 'C')])


@pytest.mark.parametrize('alpha,k,m', [
    (DNA, 4, None), (DNA, 5, None), (SELF, 3, None), (SELF, 4, None),
    (SELF2, 3, None), (SELF2, 4, None), (SELF2, 5, None),
    (MOD2, 4, 0), (MOD2, 4, 1), (MOD2, 4, 2), (MOD2, 5, 1), (MOD2, 3, None),
    (custom('selfmod', {'A': 'T', 'T': 'A', 'C': 'G', 'G': 'C', 'X': 'X'}, modified='X'), 5, 1),
])
def test_counts_match_brute_force(alpha, k, m):
    assert counts(alpha, k, m) == brute(alpha, k, m)


def test_palindrome_count_scales_with_the_number_of_fixed_points():
    """|Pi_k| = |Sigma|^(k//2) * |Fix(pi)| for odd k, so two fixed points double it."""
    assert counts(SELF, 3)[1] == 5 ** 1 * 1
    assert counts(SELF2, 3)[1] == 6 ** 1 * 2
    assert counts(SELF2, 5)[1] == 6 ** 2 * 2
    assert counts(SELF2, 4)[1] == 6 ** 2          # even k does not involve Fix(pi)
    assert counts(DNA, 3)[1] == 0                 # no fixed points, no odd palindromes


def test_enumerate_respects_max_mods():
    got = set(enumerate_kmers(MOD2, 4, 1))
    exp = {w for w in itertools.product(range(len(MOD2)), repeat=4)
           if sum(MOD2.modified[x] for x in w) <= 1}
    assert got == exp


@pytest.mark.parametrize('alpha,k,m', [(DNA, 4, None), (DNA, 5, None), (SELF, 3, None),
                                       (MOD2, 4, 1), (MOD2, 4, 2), (MOD2, 5, 1)])
def test_augmented_graph_is_valid(alpha, k, m):
    assert all(check_graph(alpha, augmented_edges(alpha, k, m)))


# ---------------------------------------------------------------- design

@pytest.mark.parametrize('alpha,k,p,m_oligos', [
    (DNA, 4, 14, 13),                              # miniABC
    (DNA, 6, 18, 165),                             # hexamers, tiled
    (with_mods('DNA', [('M5C', 'C')]), 4, 14, 62),  # DNA+5mC
    (SELF, 3, 12, 7),                              # self-complementary letter, odd k
])
def test_design_reproduces_prototype(alpha, k, p, m_oligos):
    lib = design(alpha, k, p, clamp='GC', seed=0)
    assert lib.stats['n_oligos'] == m_oligos
    r = analyze(alpha, lib.oligos, k, 'GC')
    assert r['missing'] == 0
    assert r['redundancy'] == lib.stats['redundancy']


def test_miniabc_bounds_and_master_length():
    lib = design(DNA, 4, 14, seed=3)
    assert lib.stats['master_kmers'] == 142            # O&S optimum for k=4
    assert lib.stats['bounds'] == dict(independent=13, tiled=13)
    assert lib.stats['redundancy'] == 7


def test_hexabc_bound_gap():
    lib = design(DNA, 6, 16, seed=0)
    assert lib.stats['master_kmers'] == 2140
    assert lib.stats['bounds'] == dict(independent=190, tiled=195)


@pytest.mark.parametrize('seed', range(5))
def test_mod_library_covers_everything(seed):
    lib = design(MOD2, 4, 14, max_mods=1, seed=seed)
    r = analyze(MOD2, lib.oligos, 4, 'GC', max_mods=1)
    assert r['missing'] == 0
    assert r['covered'] == counts(MOD2, 4, 1)[2]


def test_design_is_deterministic():
    a = design(DNA, 4, 14, seed=7).master
    assert a == design(DNA, 4, 14, seed=7).master


# ---------------------------------------------------------------- published libraries

def test_miniabc_master_tiles_into_published_cores():
    cores = [r['core14'] for r in read_csv('miniABC_library.csv')]
    m = DNA.encode(MINIABC_MASTER)
    for w, (i, rev) in enumerate(MINIABC_ORDER):
        c = DNA.encode(cores[i - 1])
        assert (DNA.rc(c) if rev else c) == m[11 * w: 11 * w + 14]


def test_analyze_miniabc():
    r = analyze(DNA, [x['sequence'] for x in read_csv('miniABC_library.csv')], 4, 'GC')
    assert (r['n_oligos'], r['windows'], r['missing'], r['redundancy']) == (13, 143, 0, 7)
    assert sorted(r['repeated']) == ['AATT', 'ATCG', 'ATGC', 'ATTA', 'CGGC', 'CGTA', 'GCTA']
    assert max(o['max_selfcomp'] for o in r['per_oligo']) == 4


def test_analyze_hexabc():
    r = analyze(DNA, [x['sequence_20bp'] for x in read_csv('hexABC_sequences.csv')], 6, 'GC')
    assert (r['n_oligos'], r['windows'], r['missing'], r['redundancy']) == (190, 2090, 0, 10)
    assert sorted(r['repeated'].values()) == [2] * 10


def test_analyze_reports_selfcomplementary_stretch():
    r = analyze(DNA, ['GCCATGGCGAGTATAGGC'], 4, 'GC')
    assert r['per_oligo'][0]['max_selfcomp'] == 8                   # GCCATGGC


# ---------------------------------------------------------------- alphabet & io

def test_bracket_notation_roundtrip():
    a = modxna('DNA', ['M6A', '8OG'])
    s = 'GC[M6A]T{8OG}AGC'
    x = a.encode(s)
    assert a.decode(x) == s
    assert a.decode(a.rc(x)) == 'GCT[8OG]A{M6A}GC'


def test_modxna_partner_rule():
    a = modxna('RNA', ['M6A', 'PUU', '8OG', 'M5C'])
    partner = {a.base[i]: a.base[a.comp[i]] for i in a.mods if a.symbols[i].startswith('[')}
    assert partner == {'M6A': 'U', 'PUU': 'A', '8OG': 'C', 'M5C': 'G'}


def test_modxna_catalog_sizes():
    assert len(modxna('DNA').mods) == 2 * 108
    assert len(modxna('RNA').mods) == 2 * 174
    full = dict(include_protected=True, include_duplicates=True)
    assert len(modxna('DNA', **full).mods) == 2 * 126
    assert len(modxna('RNA', **full).mods) == 2 * 194


def test_modxna_catalog_review():
    from panmer.alphabet import modxna_catalog
    cat = {b['code']: b for b in modxna_catalog()}
    assert cat['BSG']['parent'] == 'A' and cat['BSG']['protected']
    assert 'DTT' not in cat                      # canonical thymine, not a modification
    assert cat['SIA']['duplicate_of'] == 'MIA'


def test_api_roundtrip():
    out = json.loads(call('design', json.dumps(dict(alphabet=dict(nucleic='DNA', mods=['M6A']),
                                                    k=3, core=12, max_mods=1, seed=1))))
    assert out['ok'], out
    res = out['result']
    assert set(res) >= {'fasta', 'csv', 'oligos'} and 'modxna' not in res   # sequences only
    assert '[M6A]' in res['fasta'] or '{M6A}' in res['fasta']
    back = json.loads(call('analyze', json.dumps(dict(alphabet=dict(nucleic='DNA', mods=['M6A']),
                                                      k=3, max_mods=1,
                                                      oligos=[o['watson'] for o in res['oligos']]))))
    assert back['ok'] and back['result']['missing'] == 0


def test_api_reports_errors():
    out = json.loads(call('design', json.dumps(dict(alphabet=dict(preset='DNA'), k=11, core=20))))
    assert not out['ok'] and 'exceed' in out['error']


# ---------------------------------------------------------------- segments / constraints / replica

from panmer.fragments import Constraints, segments_from_master  # noqa: E402


def test_segments_cover_each_class_once():
    lib = design(DNA, 6, 16, seed=0)
    segs = segments_from_master(DNA, lib.master, 6)
    seen = []
    for s in segs:
        for j in range(len(s) - 5):
            seen.append(canonical_class(DNA, s[j:j + 6]))
    assert len(seen) == len(set(seen)) == counts(DNA, 6)[2]


@pytest.mark.parametrize('k,p', [(4, 14), (6, 16)])
def test_segmented_design_reaches_independent_bound(k, p):
    lib = design(DNA, k, p, segmented=True, seed=0)
    b = lib.stats['bounds']
    assert lib.stats['n_oligos'] == b['independent']
    assert lib.stats['mode'] == 'segments'
    r = analyze(DNA, [DNA.decode(o) for o in lib.oligos], k, 'GC')
    assert r['missing'] == 0


def test_segmented_hexamers_match_hexabc():
    """190 oligos in ~30 segments with 10 redundant windows: the deposited hexABC figures."""
    lib = design(DNA, 6, 16, segmented=True, seed=0)
    assert lib.stats['n_oligos'] == 190
    assert lib.stats['redundancy'] == 10
    assert 10 <= lib.stats['n_segments'] <= 60


def test_hard_constraints_are_satisfied():
    cons = Constraints(gc_min=0.2, gc_max=0.8, max_homopolymer=4, max_selfcomp=4)
    lib = design(DNA, 4, 14, constraints=cons, seed=0, effort=2.0)
    assert lib.stats['violations'] == 0
    r = analyze(DNA, [DNA.decode(o) for o in lib.oligos], 4, 'GC')
    assert r['missing'] == 0
    assert max(o['max_selfcomp'] for o in r['per_oligo']) <= 4
    assert max(o['max_homopolymer'] for o in r['per_oligo']) <= 4
    assert 0.2 <= min(o['gc'] for o in r['per_oligo'])
    assert max(o['gc'] for o in r['per_oligo']) <= 0.8


def test_replica_of_miniabc_has_no_positional_overlap():
    from panmer.analyze import positional_overlap
    mini = [x['sequence'] for x in read_csv('miniABC_library.csv')]
    lib = design(DNA, 4, 14, replica_of=mini, seed=0, effort=2.0)
    assert lib.stats['replica_collisions'] == 0
    got = [DNA.decode(o) for o in lib.oligos]
    assert positional_overlap(DNA, got, mini, 4) == 0
    assert analyze(DNA, got, 4, 'GC')['missing'] == 0


def test_replica_accepts_cores_as_reference():
    cores = [x['core14'] for x in read_csv('miniABC_library.csv')]
    lib = design(DNA, 4, 14, replica_of=cores, seed=1)
    assert lib.stats['replica_collisions'] == 0


def test_hexabc_minimum_path_cover_is_30_segments():
    """The deposited hexABC cores decompose into exactly 30 overlap chains (CP-SAT)."""
    pytest.importorskip('ortools')
    import sys
    sys.path.insert(0, os.path.join(HERE, '..', 'src'))
    from hexabc_segmentos_cpsat import min_path_cover
    cores = [r['core_16bp'] for r in read_csv('hexABC_sequences.csv')]
    r = min_path_cover(cores, time_limit=120)
    assert r['status'] == 'OPTIMAL'
    assert r['segments'] == r['lower_bound'] == 30
    assert (r['n_arcs'], r['n_pairs']) == (414, 207)


def test_miniabcprime2_fixes_the_selfcomplementary_defect():
    rows = read_csv('miniABCprime2_library.csv')
    r = analyze(DNA, [x['watson'] for x in rows], 4, 'GC')
    assert (len(rows), r['missing'], r['redundancy']) == (13, 0, 7)
    assert max(o['max_selfcomp'] for o in r['per_oligo']) <= 4
    mini = [x['sequence'] for x in read_csv('miniABC_library.csv')]
    from panmer.analyze import positional_overlap
    assert positional_overlap(DNA, [x['watson'] for x in rows], mini, 4) == 0


def test_phase_obstruction():
    """Re-cutting at phase s keeps a k-mer's positional class iff 2j = -(s+1) (mod sigma):
    one offset for odd sigma; two for even sigma and odd s, none for even s. The check
    s=0 -> j=5 cannot tell this from the wrong sign 2j = s-1, so test s=1 -> j=10 too."""
    for sigma in range(2, 20):
        for s in range(1, sigma):
            kept = [j for j in range(sigma)
                    if abs(2 * j - (sigma - 1)) == abs(2 * ((j + s) % sigma) - (sigma - 1))]
            assert kept == [j for j in range(sigma) if (2 * j + s + 1) % sigma == 0]
            assert len(kept) == (1 if sigma % 2 else 2 * (s % 2))
    assert [j for j in range(11) if (2 * j + 1 + 1) % 11 == 0] == [10]


def test_master_length_with_fixed_points():
    """The augmentation adds sum_{t|k} c_t Q_t edges, Q_t = primitive palindromes of length t,
    c_t = t/2 for even t and t for odd t. For DNA only even t count (O&S); with a
    self-complementary letter odd t count too: k=3 gives 69 k-mers, not (125+0)/2."""
    alphabets = [DNA, SELF, SELF2, custom('s3', {'A': 'T', 'T': 'A', 'X': 'X', 'Y': 'Y', 'Z': 'Z'}),
                 custom('allfix', {'X': 'X', 'Y': 'Y'})]
    for alpha in alphabets:
        for k in range(1, 7):
            q = {}
            for t in (d for d in range(1, k + 1) if k % d == 0):
                q[t] = counts(alpha, t)[1] - sum(q[u] for u in q if t % u == 0)
            delta = sum((t // 2 if t % 2 == 0 else t) * q[t] for t in q)
            assert sum(augmented_edges(alpha, k).values()) == len(alpha) ** k + delta
    assert design(SELF, 3, 13, seed=0).stats['master_kmers'] == 69
