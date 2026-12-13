# Authors: Pablo D. Dans, Fabiana Salazar and Marco Pasi
# Copyright (C) 2026 Dr Pablo D. Dans, DansLab, www.danslab.xyz
# SPDX-License-Identifier: MIT

"""
Viabilidad de librerias con bases modificadas (modo "<= m modificaciones por k-mero").

Cada base modificada se coloca SIEMPRE frente a su pareja canonica (A*-T, C*-G, G*-C,
T*-A, U*-A). Con alfabeto consciente de hebra, M bases modificadas dan 2M letras
orientadas (mod en Watson / mod en Crick). Recuento exacto validado por fuerza bruta.

Salida: data/viabilidad_modificaciones.csv -- maximo numero de bases modificadas M
seleccionables para que la libreria quepa en un presupuesto B de oligomeros
(cota de fragmentos independientes, ceil(N/sigma)). M=194 = catalogo modXNA entero (ARN).
"""
import math, itertools, csv, os

def alphabet(M):
    pi = dict(zip('ACGT','TGCA'))
    mods = []
    for i in range(M):
        a, b = chr(ord('H')+2*i), chr(ord('h')+2*i)   # par orientado (mod, pareja*)
        pi[a]=b; pi[b]=a; mods += [a,b]
    return pi, set(mods)

def counts(k, M, m):
    """k-meros, palindromos y clases bicatenarias con <= m posiciones modificadas.
    M bases modificadas, cada una frente a su pareja canonica -> 2M letras orientadas."""
    L = 2 * M
    total = sum(math.comb(k, j) * 4**(k-j) * L**j for j in range(min(m, k) + 1))
    if k % 2: pal = 0
    else:
        h = k // 2   # la mitad derecha la fija la izquierda; cada mod se refleja -> cuenta doble
        pal = sum(math.comb(h, j) * 4**(h-j) * L**j for j in range(min(m // 2, h) + 1))
    return total, pal, (total + pal) // 2

# validacion por fuerza bruta
for M, k, m in [(1,4,1),(2,4,2),(1,5,1),(2,5,2),(1,6,2),(2,4,0)]:
    pi, mods = alphabet(M); rc = lambda s: ''.join(pi[c] for c in reversed(s))
    W = [''.join(w) for w in itertools.product(sorted(pi), repeat=k) if sum(c in mods for c in w) <= m]
    pal = sum(w == rc(w) for w in W); cls = len({min(w, rc(w)) for w in W})
    assert counts(k, M, m) == (len(W), pal, cls), (M, k, m, counts(k, M, m), (len(W), pal, cls))
print("formula de conteo validada")

def oligos(k, M, m, p):
    return -(-counts(k, M, m)[2] // (p - k + 1))   # cota de fragmentos independientes

def max_M(k, m, p, B):
    if oligos(k, 0, m, p) > B: return None
    M = 0
    while M < 194 and oligos(k, M + 1, m, p) <= B: M += 1
    return M

rows = []
for k in (3, 4, 5, 6):
    for p in (14, 16, 18, 20, 22):
        r = dict(k=k, core=p, sigma=p-k+1, oligos_canonico=oligos(k, 0, 0, p))
        for m in (1, 2):
            for B in (200, 2000):
                v = max_M(k, m, p, B); r[f'maxM_m{m}_B{B}'] = '' if v is None else v
        rows.append(r)
with open(os.path.join(os.path.dirname(__file__), '..', 'data', 'viabilidad_modificaciones.csv'), 'w', newline='') as f:
    w = csv.DictWriter(f, fieldnames=rows[0].keys()); w.writeheader(); w.writerows(rows)
print(f"{'k':>2} {'core':>4} {'σ':>3} {'canon':>6} | m=1 B200 B2000 | m=2 B200 B2000")
for r in rows:
    print(f"{r['k']:>2} {r['core']:>4} {r['sigma']:>3} {r['oligos_canonico']:>6} | {str(r['maxM_m1_B200']):>8} {str(r['maxM_m1_B2000']):>5} | {str(r['maxM_m2_B200']):>8} {str(r['maxM_m2_B2000']):>5}")
print()
for M in (126, 194):
    for k,p in ((4,14),(3,14)):
        print(f"todo el catalogo M={M} k={k} core={p} m=1: oligos={oligos(k,M,1,p)}")
