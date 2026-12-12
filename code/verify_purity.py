#!/usr/bin/env python3
"""Exact finite check of the countdown game (raw block charts, section Examples)."""
from fractions import Fraction as F
from itertools import product

L, H = (1, 1, 1), (3, 3, 1)
SA, SB = (1, 2, 1), (2, 1, 1)
beta = F(1, 2)


def row(a, b, d):
    if d:
        return "L", L
    if a and b:
        return "H", H
    if a:
        return "A", SA
    if b:
        return "B", SB
    return "quiet", None


def assert_nash(actions, payoff):
    current = payoff(actions)
    for i in range(3):
        for a in (0, 1):
            alt = actions[:i] + (a,) + actions[i + 1:]
            assert payoff(alt)[i] <= current[i]


U = tuple(map(F, H))
e = F(1)
assert_nash((1, 1, 0), lambda a: row(*a)[1])
for n in range(1, 65):
    cont = U

    def payoff(a):
        tag, r = row(*a)
        return r if tag != "quiet" else tuple(
            (1 - beta) * L[i] + beta * cont[i] for i in range(3)
        )

    assert_nash((0, 0, 0), payoff)
    U = payoff((0, 0, 0))
    e *= beta
    assert e == F(1, 2**n) and U == (1 + 2*e, 1 + 2*e, F(1))
    assert (1 - e) + e == 1

G = [F(k, 8) for k in range(9)]
for pA, pB, pD in product(G, repeat=3):
    bad = pD + (1 - pD) * (pA * (1 - pB) + (1 - pA) * pB)
    assert (bad == 0) == (pD == 0 and pA == pB and pA in (0, 1))
for i in (0, 1):
    assert min(row(*a)[1][i] for a in product((0, 1), repeat=3) if a[i] == 1) == 1
    assert max(
        row(*a)[1][i]
        for a in product((0, 1), repeat=3)
        if a[1 - i] == 0 and a[2] == 0 and row(*a)[1]
    ) == 1
assert {row(a, b, 1)[1][2] for a, b in product((0, 1), repeat=2)} == {1}
print("64 exact countdown checks, 729 product purity checks, all security controls passed")
