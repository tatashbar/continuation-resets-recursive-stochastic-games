#!/usr/bin/env python3
"""Exact marked occupation check on the signed three-state witness.

The canonical identity is verified symbolically by source/destination
coefficients, and then rechecked on all six-variable monomials of degree <= 8.
No sampled simulation or tolerance is used.
"""
from collections import defaultdict
from fractions import Fraction as F
from math import comb
from itertools import product

r1 = tuple(map(F, (3, 2, -1, 1, 0, 0)))
r2 = tuple(map(F, (1, 1, 3, 0, 1, 0)))
A = tuple((x + y)/2 for x, y in zip(r1, r2))
B = r2
charts = [
    ("A", A, [(F(1, 2), A), (F(1, 8), B)], {1: F(1, 4), 2: F(1, 8)}, F(2)),
    ("B", B, [(F(1, 2), B)], {2: F(1, 2)}, F(1, 2)),
]
coeff, mark = defaultdict(F), defaultdict(F)
rep = []
for name, u, quiet, terminal, visits in charts:
    e = sum(terminal.values(), F(0))
    assert sum((p for p, _ in quiet), e) == 1
    b = e + sum((p * sum((v_i-u_i)**2 for v_i, u_i in zip(v, u))
                 for p, v in quiet), F(0))
    nu = visits * b
    rep.append((nu, u, quiet, b))
    coeff[u] -= nu / b
    for p, v in quiet:
        coeff[v] += nu * p / b
    for tag, p in terminal.items():
        mark[tag] += nu * p / b
    print(f"{name}: normalized scale={b}, occupation mass={nu}")
assert {v: c for v, c in coeff.items() if c} == {A: -F(1)}
assert dict(mark) == {1: F(1, 2), 2: F(1, 2)}
assert A == (F(2), F(3, 2), F(1), F(1, 2), F(1, 2), F(0))


def monomial(v, powers):
    term = F(1)
    for x, j in zip(v, powers):
        term *= x**j
    return term


checked = 0
for powers in product(range(9), repeat=6):
    if sum(powers) > 8:
        continue
    lhs = sum(nu / b * (sum(p * monomial(v, powers) for p, v in quiet)
                         - monomial(u, powers)) for nu, u, quiet, b in rep)
    assert lhs == -monomial(A, powers)
    checked += 1
assert checked == comb(14, 6)
print(f"Exact signed measure identity and {checked} monomial checks passed.")
print("Marked terminal flux: (1/2, 1/2, 0).")
