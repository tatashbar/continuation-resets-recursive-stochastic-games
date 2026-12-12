"""Two further exact checks: (1) game with two credits at one state: the stationary profile
t:100, s1:110, s2:110 with the same switch to all-zero rows is an exact Nash equilibrium with law
(2/3, 1/3); (2) countdown game: its pure stationary equilibria from t. Uses the generic functions
(absorb, need) of examples_exact.py, read from the top part of that file."""
import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction as F
from itertools import product
import importlib.util
spec = importlib.util.spec_from_file_location("oc", os.path.join(os.path.dirname(os.path.abspath(__file__)), "examples_exact.py"))
# reuse only the generic functions by exec of the top part (absorb, need)
src = open(spec.origin, encoding="utf-8").read().split("# =====")[0]
g = {}
exec(src, g)
absorb, need = g["absorb"], g["need"]

r = {"r1": (F(3), F(2), F(-1)), "r2": (F(1), F(1), F(3))}
LIVE = ["t", "s1", "s2"]
def tr(s, a):
    tab = {("t", "100"): {"s1": F(1)}, ("t", "011"): {"s2": F(1)},
           ("s1", "110"): {"r1": F(1, 4), "s2": F(1, 4), "t": F(1, 2)},
           ("s1", "001"): {"s2": F(1)},
           ("s2", "110"): {"r2": F(1, 2), "t": F(1, 2)},
           ("s2", "001"): {"s1": F(1, 2), "t": F(1, 2)}}
    return tab.get((s, a), {"t": F(1)})
PRES = {"t": "100", "s1": "110", "s2": "110"}
hon = {s: tr(s, PRES[s]) for s in LIVE}
val = absorb(hon, LIVE, lambda z: r[z] + ((F(1), F(0)) if z == "r1" else (F(0), F(1))), 5)
print("single-phase path values:", {s: [str(x) for x in val[s][0]] for s in LIVE})
for i in range(3):
    pn = LIVE + [("P", s) for s in LIVE]
    best = None
    for pol in product("01", repeat=6):
        P = dict(zip(pn, pol))
        trans = {}
        for nd in pn:
            if isinstance(nd, tuple):
                a = "".join(P[nd] if j == i else "0" for j in range(3))
                trans[nd] = {(("P", z) if z in LIVE else z): p for z, p in tr(nd[1], a).items()}
            else:
                a0 = PRES[nd]; a = a0[:i] + P[nd] + a0[i + 1:]
                trans[nd] = dict(hon[nd]) if a == a0 else {(("P", z) if z in LIVE else z): p for z, p in tr(nd, a).items()}
        v = absorb(trans, pn, lambda z: r[z], 3)["t"][0][i]
        best = v if best is None or v > best else best
    print(f"player {i+1}: honest {val['t'][0][i]}, best deviation {best}")
    need(best <= val["t"][0][i], "deviation")
print("=> stationary path + all-zero trigger is an exact Nash with law (2/3, 1/3): one promise per state, no phases")

# countdown pure stationary equilibria (actions at s only; t has one row)
L, H, SA, SB = (F(1),) * 3, (F(3), F(3), F(1)), (F(1), F(2), F(1)), (F(2), F(1), F(1))
marks = {"L": L, "H": H, "SA": SA, "SB": SB}
def out_s(a):
    a1, a2, a3 = a
    if a3: return {"L": F(1)}
    if a1 and a2: return {"H": F(1)}
    if a1: return {"SA": F(1)}
    if a2: return {"SB": F(1)}
    return {"t": F(1, 2), "s": F(1, 2)}
def trc(st, a):
    return {"s": F(1)} if st == "t" else out_s(a)
for prof in product((0, 1), repeat=3):
    trans = {"t": trc("t", prof), "s": trc("s", prof)}
    hv = absorb(trans, ["t", "s"], lambda z: marks[z], 3)["t"][0]
    ok = True
    for i in range(3):
        a = list(prof); a[i] = 1 - a[i]
        t2 = {"t": trc("t", a), "s": trc("s", tuple(a))}
        if absorb(t2, ["t", "s"], lambda z: marks[z], 3)["t"][0][i] > hv[i]:
            ok = False
    print("countdown stationary", prof, "payoff", [str(x) for x in hv], "Nash" if ok else "-")
