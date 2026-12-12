"""Numerical check of the appendix on security values: the point between the one-sided sets of the product
operator F versus the best stationary independent punishment, one live state,
target player 1 (binary) against two independent binary punishers.
Each joint action (a1,a2,a3) either stays at s (prob 1) or terminates with a
reward for player 1. Never pays 0.
"""
import itertools
import random
import numpy as np

G = np.linspace(0.0, 1.0, 201)
P, Q = np.meshgrid(G, G, indexing="ij")


def probs(p, q):
    # prob of (a2,a3) with p=P(a2=1), q=P(a3=1)
    return {(0, 0): (1 - p) * (1 - q), (0, 1): (1 - p) * q,
            (1, 0): p * (1 - q), (1, 1): p * q}


def stay_term(game, a1, p, q):
    pr = probs(p, q)
    S = 0.0
    T = 0.0
    for b, w in pr.items():
        kind, r = game[(a1,) + b]
        if kind == "stay":
            S = S + w
        else:
            T = T + w * r
    return S, T


_CACHE = {}


def F(game, w):
    key = id(game)
    if key not in _CACHE:
        _CACHE.clear()
        _CACHE[key] = [stay_term(game, a1, P, Q) for a1 in (0, 1)]
    (S0, T0), (S1, T1) = _CACHE[key]
    return np.min(np.maximum(S0 * w + T0, S1 * w + T1))


def m_stationary(game):
    vals = []
    for a1 in (0, 1):
        S, T = stay_term(game, a1, P, Q)
        with np.errstate(divide="ignore", invalid="ignore"):
            v = np.where(S < 1 - 1e-12, T / np.maximum(1 - S, 1e-300), 0.0)
        vals.append(v)
    return float(np.min(np.maximum(vals[0], vals[1])))


def everett(game, lo=-3.0, hi=3.0, n=1201):
    ws = np.linspace(lo, hi, n)
    cplus = []
    cminus = []
    for w in ws:
        f = F(game, w)
        if f >= w - 1e-12 and (w <= 0 or f > w + 1e-9):
            cplus.append(w)
        if f <= w + 1e-12 and (w >= 0 or f < w - 1e-9):
            cminus.append(w)
    return max(cplus), min(cminus)


random.seed(7)
worst = 0.0
for trial in range(40):
    game = {}
    for a in itertools.product((0, 1), repeat=3):
        if random.random() < 0.35:
            game[a] = ("stay", 0)
        else:
            game[a] = ("term", random.choice([-2, -1, 0, 1, 2]))
    ms = m_stationary(game)
    cp, cm = everett(game)
    gap = max(abs(ms - cp), abs(ms - cm))
    worst = max(worst, gap)
    print(f"trial {trial:2d}: stationary min {ms:+.4f}  sup C+ {cp:+.4f}  inf C- {cm:+.4f}")
print("largest discrepancy", worst)
