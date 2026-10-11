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
MOD2 = with_mods('DNA', [('M6A', 'A'), ('M5C', 'C')])


@pytest.mark.parametrize('alpha,k,m', [
    (DNA, 4, None), (DNA, 5, None), (SELF, 3, None), (SELF, 4, None),
    (MOD2, 4, 0), (MOD2, 4, 1), (MOD2, 4, 2), (MOD2, 5, 1), (MOD2, 3, None),
    (custom('selfmod', {'A': 'T', 'T': 'A', 'C': 'G', 'G': 'C', 'X': 'X'}, modified='X'), 5, 1),
])
def test_counts_match_brute_force(alpha, k, m):
    assert counts(alpha, k, m) == brute(alpha, k, m)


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
    assert res['modxna'].count('modxna') >= 1 and 'DPO DC2 M6A' in res['modxna']
    back = json.loads(call('analyze', json.dumps(dict(alphabet=dict(nucleic='DNA', mods=['M6A']),
                                                      k=3, max_mods=1,
                                                      oligos=[o['watson'] for o in res['oligos']]))))
    assert back['ok'] and back['result']['missing'] == 0


def test_api_reports_errors():
    out = json.loads(call('design', json.dumps(dict(alphabet=dict(preset='DNA'), k=11, core=20))))
    assert not out['ok'] and 'exceed' in out['error']
