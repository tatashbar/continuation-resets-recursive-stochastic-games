#!/usr/bin/env python3
"""Exact standard-library check of the game with two credits at one state (section Examples)."""
from fractions import Fraction as F
from itertools import combinations, product

LIVE = ("t", "s1", "s2")
MARKS = ("R1", "R2")
ROWS = tuple("".join(a) for a in product("01", repeat=3))
REWARD = {"R1": (F(3), F(2), F(-1)), "R2": (F(1), F(1), F(3))}
TABLE = {(s, a): {"t": F(1)} for s in LIVE for a in ROWS}
TABLE.update({
    ("t", "100"): {"s1": F(1)},
    ("t", "011"): {"s2": F(1)},
    ("s1", "110"): {"R1": F(1, 4), "s2": F(1, 4), "t": F(1, 2)},
    ("s1", "001"): {"s2": F(1)},
    ("s2", "110"): {"R2": F(1, 2), "t": F(1, 2)},
    ("s2", "001"): {"s1": F(1, 2), "t": F(1, 2)},
})
for law in TABLE.values():
    assert all(p > 0 for p in law.values()) and sum(law.values()) == 1
    assert all(z in LIVE + MARKS for z in law)


def joint_with(i, b):
    return "".join(b if j == i else "0" for j in range(3))


# Exact zero scalar security. All opponents choose zero: the lone deviator
# cannot make 110. Conversely i can prevent that row against any opponents.
for i in range(3):
    for state in LIVE:
        for b in "01":
            assert not (TABLE[state, joint_with(i, b)].keys() & set(MARKS))
        blocking = "1" if i == 2 else "0"
        for row in ROWS:
            if row[i] == blocking:
                assert not (TABLE[state, row].keys() & set(MARKS))

# The Bellman recursion maximizes over all joint moves, hence upper bounds
# arbitrary history-dependent or randomized controls. Iterate its two-step
# bound conditionally to get Pr(t-or-terminal hit time > L) <= 2^(-floor(L/2)).
outside = ("s1", "s2")
stay = {s: F(1) for s in outside}
for _ in range(2):
    stay = {s: max(sum(p * stay.get(z, F(0))
                       for z, p in TABLE[s, a].items())
                   for a in ROWS) for s in outside}
assert stay == {"s1": F(1, 2), "s2": F(1, 2)}

# Enumerate every nonempty proper pure-controllable invariant live subset.
invariants = set()
for n in range(1, len(LIVE)):
    for members in combinations(LIVE, n):
        S = frozenset(members)
        if all(any(set(TABLE[s, a]) <= S for a in ROWS) for s in S):
            invariants.add(S)
assert invariants == {
    frozenset(("t",)), frozenset(("t", "s1")), frozenset(("t", "s2")),
}
# The two proper two-state sets have explicit communicating pure policies.
for row, region in (("100", "s1"), ("011", "s2")):
    assert TABLE["t", row] == {region: F(1)}
    assert TABLE[region, "000"] == {"t": F(1)}

# Each player's fixed bit leaves a transition change available to the others;
# and a nonzero mixed difference in P(t) rules out additive live transitions.
for state in LIVE:
    for i in range(3):
        assert any(
            TABLE[state, a] != TABLE[state, b]
            for a in ROWS for b in ROWS if a[i] == b[i]
        )
    p = lambda a: TABLE[state, a].get("t", F(0))
    assert p("110") - p("100") - p("010") + p("000") != 0

# The phase label matters at the literal return to t: use A after s1,
# B after s2. Start at tA.
PHASES = ("tA", "tB", "s1", "s2")
PRESCRIBED = {
    "tA": ("t", "100"), "tB": ("t", "011"),
    "s1": ("s1", "110"), "s2": ("s2", "110"),
}
CHAIN = {}
for phase, (s, a) in PRESCRIBED.items():
    successor = "tA" if phase == "s1" else "tB"
    CHAIN[phase] = {successor if z == "t" else z: p
                    for z, p in TABLE[s, a].items()}


def solve(A, b):
    """Gauss-Jordan elimination over rational numbers."""
    rows = [list(r) + [rhs] for r, rhs in zip(A, b)]
    n = len(rows)
    for j in range(n):
        k = next(k for k in range(j, n) if rows[k][j])
        rows[j], rows[k] = rows[k], rows[j]
        scale = rows[j][j]
        rows[j] = [x / scale for x in rows[j]]
        for k in range(n):
            if k != j:
                scale = rows[k][j]
                rows[k] = [x - scale*y for x, y in zip(rows[k], rows[j])]
    return tuple(row[-1] for row in rows)


M = [[F(i == j) - CHAIN[s].get(z, F(0)) for j, z in enumerate(PHASES)]
     for i, s in enumerate(PHASES)]
law = {terminal: solve(M, [CHAIN[s].get(terminal, F(0)) for s in PHASES])
       for terminal in MARKS}
for j in range(len(PHASES)):
    assert all(law[z][j] >= 0 for z in MARKS)
    assert sum(law[z][j] for z in MARKS) == 1
assert law["R1"] == (F(1, 2), F(0), F(1, 2), F(0))
assert law["R2"] == (F(1, 2), F(1), F(1, 2), F(1))
V = {phase: tuple(sum(law[z][j] * REWARD[z][i] for z in MARKS)
                  for i in range(3))
     for j, phase in enumerate(PHASES)}
assert V == {
    "tA": (F(2), F(3, 2), F(1)), "tB": (F(1), F(1), F(3)),
    "s1": (F(2), F(3, 2), F(1)), "s2": (F(1), F(1), F(3)),
}

# Under compliance V solves the Bellman equality. Under every first
# unilateral action change the actual successor is live, then opponents'
# all-zero rows ensure forever-zero reward. Thus V is a bounded
# supermartingale against each unilateral deviation until the trigger,
# and nonnegative on live paths where no trigger/absorption ever occurs.
for phase, (s, a) in PRESCRIBED.items():
    for i in range(3):
        step = sum(p * (REWARD[z][i] if z in MARKS else V[z][i])
                   for z, p in CHAIN[phase].items())
        assert V[phase][i] == step and step >= 0
        changed = a[:i] + ("0" if a[i] == "1" else "1") + a[i+1:]
        assert TABLE[s, changed] == {"t": F(1)}

print("Scalar security: (0, 0, 0) at every live state")
print("Max two-step nonregeneration: s1 = 1/2, s2 = 1/2")
print("Proper controllable invariant sets: {t}, {t,s1}, {t,s2}")
print("Each live row is neither single-controller nor additive")
print("Root tA terminal law: R1 = 1/2, R2 = 1/2, Never = 0")
print("Root tA payoff: (2, 3/2, 1); exact unilateral guards passed")

