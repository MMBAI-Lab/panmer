# Authors: Pablo D. Dans, Fabiana Salazar and Marco Pasi
# Copyright (C) 2026 Dr Pablo D. Dans, DansLab, www.danslab.xyz
# SPDX-License-Identifier: MIT

"""
Exact minimum number of segments of the deposited hexABC library.

Each of the 190 cores (16 bp) is placed in one of its two orientations and chained with
its neighbours by an exact 5-nt (k-1) overlap. A *segment* is a maximal such chain. The
question "how many segments does hexABC consist of?" is therefore a minimum path cover of
the oriented overlap graph, with the extra condition that exactly one orientation of each
core is used.

Modelled with CP-SAT's AddMultipleCircuit on 380 orientation nodes plus a depot: every
circuit through the depot is one segment, an unvisited node carries a self-loop, and the
objective counts the arcs leaving the depot.

Run: python src/hexabc_segmentos_cpsat.py [--cores FILE] [--time 600]
"""
import argparse
import collections
import csv
import os

from ortools.sat.python import cp_model

K = 6                      # hexamers; cores overlap by K-1 = 5 nt
HERE = os.path.dirname(os.path.abspath(__file__))
DEFAULT = os.path.join(HERE, '..', 'data', 'hexABC_sequences.csv')


def rc(s):
    return s[::-1].translate(str.maketrans('ACGT', 'TGCA'))


def build(cores, k=K):
    """Oriented overlap graph: node (i, o) is core i forward (o=0) or reverse (o=1)."""
    seqs = {(i, o): (c if o == 0 else rc(c)) for i, c in enumerate(cores) for o in (0, 1)}
    heads = collections.defaultdict(list)
    for n, s in seqs.items():
        heads[s[:k - 1]].append(n)
    arcs = [(u, v) for u, s in seqs.items() for v in heads[s[-(k - 1):]] if u[0] != v[0]]
    return seqs, arcs


def min_path_cover(cores, k=K, time_limit=600, workers=8, log=False):
    seqs, arcs = build(cores, k)
    nodes = sorted(seqs)
    idx = {n: i + 1 for i, n in enumerate(nodes)}      # 0 is the depot
    m = cp_model.CpModel()
    graph, starts, unused = [], [], collections.defaultdict(list)
    for n in nodes:
        i = idx[n]
        s = m.NewBoolVar(f'start_{i}')
        graph.append((0, i, s))
        starts.append(s)
        graph.append((i, 0, m.NewBoolVar(f'end_{i}')))
        skip = m.NewBoolVar(f'skip_{i}')
        graph.append((i, i, skip))                    # self-loop = node not visited
        unused[n[0]].append(skip)
    for u, v in arcs:
        graph.append((idx[u], idx[v], m.NewBoolVar(f'a_{idx[u]}_{idx[v]}')))
    m.AddMultipleCircuit(graph)
    for i, lits in unused.items():                    # exactly one orientation per core
        m.AddExactlyOne([l.Not() for l in lits])
    # a segment and its reverse complement are the same segment: fix one orientation
    m.Add(unused[0][0] == 0)
    m.Minimize(sum(starts))

    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = float(time_limit)
    solver.parameters.num_search_workers = workers
    solver.parameters.log_search_progress = log
    status = solver.Solve(m)
    return dict(status=solver.StatusName(status),
                segments=int(solver.ObjectiveValue()) if status in
                (cp_model.OPTIMAL, cp_model.FEASIBLE) else None,
                lower_bound=int(solver.BestObjectiveBound()),
                n_cores=len(cores), n_arcs=len(arcs),
                n_pairs=len({frozenset((u[0], v[0])) for u, v in arcs}),
                seconds=round(solver.WallTime(), 1))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--cores', default=DEFAULT)
    ap.add_argument('--column', default='core_16bp')
    ap.add_argument('--time', type=float, default=600)
    ap.add_argument('--log', action='store_true')
    a = ap.parse_args()
    with open(a.cores) as f:
        cores = [r[a.column] for r in csv.DictReader(f)]
    r = min_path_cover(cores, time_limit=a.time, log=a.log)
    print(f"cores               {r['n_cores']}")
    print(f"oriented arcs       {r['n_arcs']}  ({r['n_pairs']} distinct core pairs)")
    print(f"status              {r['status']}  in {r['seconds']} s")
    print(f"minimum segments    {r['segments']}   (proved lower bound {r['lower_bound']})")


if __name__ == '__main__':
    main()
