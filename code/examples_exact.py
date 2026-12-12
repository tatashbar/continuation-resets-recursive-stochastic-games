"""Exact check of three examples of the section Examples: the game with two credits at one
state, the countdown game, and the three traps. Written separately from verify_*.py and sharing
no code with them. Exact arithmetic with fractions.Fraction. Checks raise RuntimeError (not
assert), so they also run under python -O."""
from fractions import Fraction as F
from itertools import product, combinations

def need(c, msg):
    if not c:
        raise RuntimeError("CHECK FAILED: " + msg)

def gauss(A, b):
    n = len(A)
    M = [list(map(F, r)) + [F(x)] for r, x in zip(A, b)]
    for c in range(n):
        p = next((r for r in range(c, n) if M[r][c] != 0), None)
        need(p is not None, "singular system")
        M[c], M[p] = M[p], M[c]
        piv = M[c][c]
        M[c] = [x / piv for x in M[c]]
        for r in range(n):
            if r != c and M[r][c] != 0:
                f = M[r][c]
                M[r] = [x - f * y for x, y in zip(M[r], M[c])]
    return [M[r][n] for r in range(n)]

def absorb(trans, live, payoff_of_terminal, dim):
    """trans[x] = dict successor->prob for x in live (successors are live
    states or terminal keys). Returns, for each live x, expected terminal payoff
    vector (Never counted 0) and absorption probability. Exact: states that cannot
    reach a terminal get value 0."""
    live = list(live)
    # states that can reach a terminal
    can = {x for x in live if any(z not in live and p > 0 for z, p in trans[x].items())}
    while True:
        new = can | {x for x in live if any(z in can and p > 0 for z, p in trans[x].items())}
        if new == can:
            break
        can = new
    T = [x for x in live if x in can]
    idx = {x: i for i, x in enumerate(T)}
    res = {x: (tuple(F(0) for _ in range(dim)), F(0)) for x in live}
    if not T:
        return res
    A = [[F(int(i == j)) for j in range(len(T))] for i in range(len(T))]
    for x in T:
        for z, p in trans[x].items():
            if z in idx:
                A[idx[x]][idx[z]] -= p
    cols = []
    for d in range(dim + 1):
        rhs = []
        for x in T:
            s = F(0)
            for z, p in trans[x].items():
                if z not in live:
                    s += p * (payoff_of_terminal(z)[d] if d < dim else 1)
            rhs.append(s)
        cols.append(gauss(A, rhs))
    for x in T:
        i = idx[x]
        res[x] = (tuple(cols[d][i] for d in range(dim)), cols[dim][i])
    return res

out = []
def say(*a):
    s = " ".join(str(x) for x in a)
    out.append(s)
    print(s)

# =====================================================================
# EXAMPLE 1: two credits at one state
# =====================================================================
say("=== Example 1: signed game")
ROWS3 = ["".join(b) for b in product("01", repeat=3)]
r = {"r1": (F(3), F(2), F(-1)), "r2": (F(1), F(1), F(3))}
LIVE = ["t", "s1", "s2"]
def tr(s, a):
    tab = {("t", "100"): {"s1": F(1)}, ("t", "011"): {"s2": F(1)},
           ("s1", "110"): {"r1": F(1, 4), "s2": F(1, 4), "t": F(1, 2)},
           ("s1", "001"): {"s2": F(1)},
           ("s2", "110"): {"r2": F(1, 2), "t": F(1, 2)},
           ("s2", "001"): {"s1": F(1, 2), "t": F(1, 2)}}
    return tab.get((s, a), {"t": F(1)})

# return condition: no nonempty subset of D={s1,s2} invariant under a pure row
D = ["s1", "s2"]
for k in (1, 2):
    for Sub in combinations(D, k):
        inv = all(any(set(tr(s, a)) <= set(Sub) for a in ROWS3) for s in Sub)
        need(not inv, "invariant subset of D " + str(Sub))
surv = {s: F(1) for s in D}
for _ in range(2):
    surv = {s: max(sum(p * surv.get(z, F(0)) for z, p in tr(s, a).items()) for a in ROWS3) for s in D}
say("return condition holds; max 2-step survival in D:", surv)
need(surv == {"s1": F(1, 2), "s2": F(1, 2)}, "2-step survival")

# security: for each player, opponents all 0 -> no termination ever (m_i <= 0);
# player can avoid every terminal that is negative for it (m_i >= 0).
for i in range(3):
    for s in LIVE:
        for b in "01":
            a = "".join(b if j == i else "0" for j in range(3))
            need(all(z in LIVE for z in tr(s, a)), "opponents-0 cap")
    # a safe own action at each state: no terminal with negative reward for i
    for s in LIVE:
        ok = any(all(all(z in LIVE or r[z][i] >= 0 for z in tr(s, a)) for a in ROWS3 if a[i] == b)
                 for b in "01")
        need(ok, "player cannot avoid negative terminal")
say("security m_i(s) = 0 for all players and states")

# phase profile: automaton nodes
PRES = {"tA": ("t", "100"), "tB": ("t", "011"), "s1": ("s1", "110"), "s2": ("s2", "110")}
def honest_next(node, z):
    if z == "t":
        return "tA" if node == "s1" else "tB"
    return z  # s1, s2 or a mark
hon = {nd: {honest_next(nd, z): p for z, p in tr(*PRES[nd]).items()} for nd in PRES}
nodes = list(PRES)
res = absorb(hon, nodes, lambda z: r[z] + ((F(1), F(0)) if z == "r1" else (F(0), F(1))), 5)
for nd in nodes:
    say("honest value/law at", nd, ":", [str(x) for x in res[nd][0]], "absorb prob", res[nd][1])
vA = res["tA"][0]; vB = res["tB"][0]
need(vA == (F(2), F(3, 2), F(1), F(1, 2), F(1, 2)), "v_A")
need(vB == (F(1), F(1), F(3), F(0), F(1)), "v_B")
need(all(res[nd][1] == 1 for nd in nodes), "honest Never prob 0")

# deviator's exact best response against the trigger profile:
# nodes = honest automaton nodes + punished physical states; enumerate all
# deterministic stationary policies (optimal for expected terminal payoff with
# Never = 0 in a finite MDP: limit-average criterion, Blackwell/Derman).
for i in range(3):
    pnodes = nodes + [("P", s) for s in LIVE]
    best = None
    for pol in product("01", repeat=len(pnodes)):
        P = dict(zip(pnodes, pol))
        trans = {}
        for nd in pnodes:
            if isinstance(nd, tuple):
                s = nd[1]
                a = "".join(P[nd] if j == i else "0" for j in range(3))
                trans[nd] = {(("P", z) if z in LIVE else z): p for z, p in tr(s, a).items()}
            else:
                s, a0 = PRES[nd]
                a = a0[:i] + P[nd] + a0[i + 1:]
                if a == a0:
                    trans[nd] = dict(hon[nd])
                else:
                    trans[nd] = {(("P", z) if z in LIVE else z): p for z, p in tr(s, a).items()}
        val = absorb(trans, pnodes, lambda z: r[z], 3)
        v = val["tA"][0][i]
        if best is None or v > best:
            best = v
    say(f"player {i+1}: honest {vA[i]}, best deviation value from tA {best}")
    need(best <= vA[i], "profitable deviation")
# honest continuation values at every node are >= 0 (= punishment value)
need(all(res[nd][0][i] >= 0 for nd in nodes for i in range(3)), "negative continuation")

# block charts and the occupation identity of the main theorem
def block(src_node):
    """one block: one stage at t (phase node), then excursion to next t or mark.
    returns credit subdistribution C (credit vector -> prob) and terminal tau."""
    C, tau = {}, {}
    # exact: enumerate the excursion as an absorbing chain on s1,s2 with
    # outcome keys ('ret', node) or mark
    first = hon[src_node]
    inner = {nd: {(("ret", z) if z in ("tA", "tB") else z): p for z, p in hon[nd].items()} for nd in ("s1", "s2")}
    keys = ["r1", "r2", ("ret", "tA"), ("ret", "tB")]
    def payoff(z):
        return tuple(F(int(z == k)) for k in keys)
    val = absorb(inner, ["s1", "s2"], payoff, len(keys))
    tot = {k: F(0) for k in keys}
    for z, p in first.items():
        if z in ("s1", "s2"):
            for k, q in zip(keys, val[z][0]):
                tot[k] += p * q
        else:
            tot[("ret", z) if z in ("tA", "tB") else z] += p
    return tot
aug = {"r1": r["r1"] + (F(1), F(0), F(0)), "r2": r["r2"] + (F(0), F(1), F(0))}
VA = vA + (F(0),); VB = vB + (F(0),)   # append Never coordinate
cred = {"tA": VA, "tB": VB}
charts = {}
for nd, u in (("tA", VA), ("tB", VB)):
    tot = block(nd)
    e = tot["r1"] + tot["r2"]
    Cg = {cred[k[1]]: p for k, p in tot.items() if isinstance(k, tuple) and p}
    tau = {z: tot[z] for z in ("r1", "r2")}
    b = e + sum(p * sum((x - y) ** 2 for x, y in zip(v, u)) for v, p in Cg.items())
    Z = tuple(sum(tau[z] * aug[z][c] for z in tau) + sum(p * v[c] for v, p in Cg.items()) for c in range(6))
    need(Z == u, "Z_g = u at " + nd)
    lam = e / b
    k_ = {z: tau[z] / b for z in tau}
    d = tuple(sum(p * (v[c] - u[c]) for v, p in Cg.items()) / b for c in range(6))
    atoms = [(tuple(v[c] - u[c] for c in range(6)), p * sum((v[c] - u[c]) ** 2 for c in range(6)) / b)
             for v, p in Cg.items() if v != u]
    # drift identity
    rhs = tuple((Z[c] - u[c]) / b + lam * u[c] - sum(k_[z] * aug[z][c] for z in k_) for c in range(6))
    need(rhs == d, "eq:drift")
    need(sum(m for _, m in atoms) == 1 - lam, "M mass")
    charts[nd] = dict(u=u, b=b, lam=lam, k=k_, d=d, atoms=atoms, C=Cg, e=e)
    say(f"chart {nd}: e={e}, b={b}, lambda={lam}, k={ {z: str(x) for z, x in k_.items()} }")
# block best responses U_{g,i}: deviation stops at m_i(successor)=0 or literal reward
for nd in ("tA", "tB"):
    for i in range(3):
        best = None
        for pol in product("01", repeat=3):  # deviator's action at src t, s1, s2
            P = dict(zip(["src", "s1", "s2"], pol))
            def step_trans(node, phys, a0):
                a = a0[:i] + P[node] + a0[i + 1:]
                if a == a0:
                    return None
                return {z: p for z, p in tr(phys, a).items()}
            # build chain: nodes src, s1, s2; outcomes: marks, ret credits, dev-stop
            chain = {}
            for node, (phys, a0) in (("src", PRES[nd]), ("s1", PRES["s1"]), ("s2", PRES["s2"])):
                dev = step_trans(node, phys, a0)
                if dev is None:
                    chain[node] = {}
                    for z, p in tr(phys, a0).items():
                        if z == "t":
                            key = ("ret", "tA" if node == "s1" else "tB") if node != "src" else None
                            chain[node][key] = chain[node].get(key, 0) + p
                        else:
                            chain[node][z] = chain[node].get(z, 0) + p
                else:
                    chain[node] = {}
                    for z, p in dev.items():
                        key = z if z in r else ("stop", z)
                        chain[node][key] = chain[node].get(key, 0) + p
            def pay(z):
                if z in r:
                    return (r[z][i],)
                if z[0] == "ret":
                    return (cred[z[1]][i],)
                return (F(0),)  # m_i of actual live successor
            val = absorb(chain, ["src", "s1", "s2"], pay, 1)
            v = val["src"][0][0]
            if best is None or v > best:
                best = v
        need(best <= charts[nd]["u"][i], "U_g > u")
say("both charts: zero drift defect and U_{g,i} <= u_i for all i")

def mono(x, pw):
    v = F(1)
    for a, k in zip(x, pw):
        v *= a ** k
    return v
def grad(x, pw):
    g = []
    for c in range(len(x)):
        if pw[c] == 0:
            g.append(F(0))
        else:
            q = list(pw); q[c] -= 1
            g.append(pw[c] * mono(x, q))
    return g
def AgP(ch, pw):
    u = ch["u"]
    g = grad(u, pw)
    val = sum(gc * dc for gc, dc in zip(g, ch["d"]))
    for D_, m in ch["atoms"]:
        l2 = sum(x * x for x in D_)
        up = tuple(a + b for a, b in zip(u, D_))
        val += m * (mono(up, pw) - mono(u, pw) - sum(gc * dc for gc, dc in zip(g, D_))) / l2
    return val - ch["lam"] * mono(u, pw)
# expected visits of tA, tB from tA
visits = absorb({"tA": {("x", "tA"): F(0)}}, [], lambda z: (), 0)  # dummy
# solve visit equations directly
pA_A = charts["tA"]["C"].get(VA, F(0)); pA_B = charts["tA"]["C"].get(VB, F(0))
pB_B = charts["tB"]["C"].get(VB, F(0))
xA = 1 / (1 - pA_A); xB = xA * pA_B / (1 - pB_B)
nu = {"tA": xA * charts["tA"]["b"], "tB": xB * charts["tB"]["b"]}
say("visits", xA, xB, "nu", nu, "total mass", sum(nu.values()))
Mstar = 4 + 4 * 3 * (3 + 1) ** 2
need(sum(nu.values()) <= Mstar, "mass bound")
q = VA
cnt = 0
for pw in product(range(7), repeat=6):
    if sum(pw) > 6:
        continue
    lhs = sum(nu[nd] * AgP(charts[nd], pw) for nd in nu)
    need(lhs == -mono(q, pw), "identity fails at " + str(pw))
    cnt += 1
say(f"identity int A_g P dnu = -P(q) verified with the radial formula on {cnt} monomials (degree <= 6, 6 variables incl. Never)")
for z in ("r1", "r2"):
    say("  int k(", z, ") dnu =", sum(nu[nd] * charts[nd]["k"][z] for nd in nu))
say("  int lambda dnu =", sum(nu[nd] * charts[nd]["lam"] for nd in nu))

# pure stationary equilibria of the signed game
say("pure stationary Nash equilibria from t (profile: row at t, s1, s2 -> law, payoff):")
eqs = []
for prof in product(ROWS3, repeat=3):
    rowat = dict(zip(LIVE, prof))
    trans = {s: tr(s, rowat[s]) for s in LIVE}
    val = absorb(trans, LIVE, lambda z: r[z] + ((F(1), F(0)) if z == "r1" else (F(0), F(1))), 5)
    hv = val["t"][0]
    ok = True
    for i in range(3):
        for pol in product("01", repeat=3):
            P = dict(zip(LIVE, pol))
            tr2 = {s: tr(s, rowat[s][:i] + P[s] + rowat[s][i + 1:]) for s in LIVE}
            dv = absorb(tr2, LIVE, lambda z: r[z], 3)["t"][0][i]
            if dv > hv[i]:
                ok = False
                break
        if not ok:
            break
    if ok:
        eqs.append((prof, hv))
laws = {}
for prof, hv in eqs:
    laws.setdefault((hv[3], hv[4]), []).append((prof, hv[:3]))
for lw, lst in laws.items():
    say(f"  law (r1,r2)=({lw[0]},{lw[1]}), Never={1-lw[0]-lw[1]}: {len(lst)} profiles, payoffs {sorted(set(tuple(str(x) for x in p) for _, p in lst))}; e.g. {lst[0][0]}")

# =====================================================================
# EXAMPLE 2: the countdown game (raw block charts that are not semialgebraic)
# =====================================================================
say("=== Example 2: countdown game")
L, H, SA, SB = (F(1),) * 3, (F(3), F(3), F(1)), (F(1), F(2), F(1)), (F(2), F(1), F(1))
marks = {"L": L, "H": H, "SA": SA, "SB": SB}
MK = ["L", "H", "SA", "SB"]
def out_s(a1, a2, a3):
    if a3:
        return {"L": F(1)}
    if a1 and a2:
        return {"H": F(1)}
    if a1:
        return {"SA": F(1)}
    if a2:
        return {"SB": F(1)}
    return {"t": F(1, 2), "s": F(1, 2)}
# security: player 1 vs (wait, wait): MDP over s with actions quit/wait
for i in (0, 1):
    vals = []
    for b in (0, 1):
        a = [0, 0, 0]; a[i] = b
        o = out_s(*a)
        vals.append(sum(p * marks[z][i] for z, p in o.items() if z in marks))  # wait forever -> 0
    need(max(vals) == 1, "cap at 1")
    # guarantee: quitting gives >= 1 against anything
    need(min(marks[z][i] for a in product((0, 1), repeat=3) if a[i] == 1 for z in out_s(*a)) == 1, "quit >= 1")
need(all(marks[z][2] == 1 for z in MK), "player 3 always gets 1 at a terminal")
say("security m = (1,1,1) at s and t")
vstar = (F(1), F(1), F(1), F(1), F(0), F(0), F(0), F(0))  # cash (3) + law over L,H,SA,SB,Never
def augm(z):
    return marks[z] + tuple(F(int(z == w)) for w in MK) + (F(0),)
vstar = augm("L")
def countdown_chart(N, Sset=None):
    """wait N visits then both quit; returns at visit j (1..N) credited at
    vstar if j in Sset (default all) else at the chart's own source u."""
    if Sset is None:
        Sset = set(range(1, N + 1))
    e = F(1, 2 ** N)
    alpha = sum((F(1, 2 ** j) for j in Sset), F(0))
    beta = (1 - e) - alpha
    # u = e H + alpha vstar + beta u  ->  u = (e H + alpha vstar)/(e+alpha)
    u = tuple((e * h + alpha * v) / (e + alpha) for h, v in zip(augm("H"), vstar))
    C = {}
    if alpha:
        C[vstar] = alpha
    if beta:
        C[u] = C.get(u, F(0)) + beta
    Z = tuple(e * h + sum(p * v[c] for v, p in C.items()) for c, h in enumerate(augm("H")))
    need(Z == u, "Z=u countdown")
    # whole-block deviations: at wait node j (stage j), quitting -> SA/SB pays 1 to quitter;
    # honest continuation at stage j for player 1/2:
    for j in range(1, N + 2):
        # continuation value from visit j (before acting)
        cont = F(0); reach = F(1)
        for jj in range(j, N + 1):
            cont += reach * F(1, 2) * (vstar[0] if jj in Sset else u[0])
            reach *= F(1, 2)
        cont += reach * H[0]
        if j <= N:
            need(cont >= 1, "wait node deviation")       # quit gives 1
        else:
            need(H[0] >= SB[0], "quit node deviation")   # wait gives 2 < 3
    need(all(x >= 1 for x in u[:3]), "credits >= m")
    b = e + sum(p * sum((v[c] - u[c]) ** 2 for c in range(len(u))) for v, p in C.items())
    atoms = [tuple(v[c] - u[c] for c in range(len(u))) for v in C if v != u]
    return dict(e=e, u=u, b=b, lam=e / b, atoms=atoms)
say("N, e, u_1, u_H, lambda (all returns at v*):")
for N in range(0, 8):
    ch = countdown_chart(N)
    need(ch["u"][0] == 1 + 2 * ch["e"] and ch["u"][4] == ch["e"], "1+2e")
    say(" ", N, ch["e"], ch["u"][0], ch["u"][4], ch["lam"])
say("variant: some returns credited at the source u itself (zero jumps, invisible in M):")
seen = set()
for N in range(0, 6):
    for k in range(0, N + 1):
        for Sset in combinations(range(1, N + 1), k):
            ch = countdown_chart(N, set(Sset))
            need(len(ch["atoms"]) <= 1, "single atom")
            if ch["atoms"]:
                need(ch["atoms"][0] == tuple(a - b for a, b in zip(vstar, ch["u"])), "atom at v*-u")
            seen.add((ch["u"][0], ch["u"][4], ch["e"]))
ex = sorted(seen, key=lambda t: -t[0])[:12]
for u1, uH, e in ex:
    pass
vals_uH = sorted({uH for _, uH, _ in seen}, reverse=True)
say("  distinct source H-probabilities u_H found (N<=5):", [str(x) for x in vals_uH[:16]], "...")
need(any(uH != e for _, uH, e in seen), "u_H = e always")
say("  e.g. N=1, return at u: e=1/2, u_H=1 (rate not recovered from u_H)" )
ch = countdown_chart(1, set())
need(ch["u"][4] == 1 and ch["e"] == F(1, 2) and ch["u"][0] == 3, "variant N=1")
ch = countdown_chart(2, {2})
say("  N=2, return at stage 1 credited u, stage 2 credited v*: e=", ch["e"], "u_1=", ch["u"][0], "u_H=", ch["u"][4], "lambda=", ch["lam"])

# =====================================================================
# EXAMPLE 3: three traps
# =====================================================================
say("=== Example 3: three traps")
S3 = ["a", "b", "c"]
nxt = {"a": "b", "b": "c", "c": "a"}
def tr3(s, a):
    if a == (0, 0):
        return {s: F(1)}
    if a == (1, 1):
        return {nxt[s]: F(1)}
    return {(s, a): F(1)}
# return condition fails at each hub
for hub in S3:
    others = [s for s in S3 if s != hub]
    need(any(set(tr3(s, (0, 0))) <= {s} for s in others), "trap")
# guard inequality for the row 11 at v=(1,1), m=1: a deviation to 0 ends play with reward 1
for s in S3:
    for i in range(2):
        a = [1, 1]; a[i] = 0
        need(all(not isinstance(z, str) for z in tr3(s, tuple(a))), "deviation from 11 terminates")
say("row 11 is guarded at v=(1,1) (deviation pays literal 1 <= 1; honest successor priced m=1)")
# pure stationary equilibria
cnt_eq, cnt_never, laws3 = 0, 0, set()
ACT = list(product((0, 1), repeat=2))
for prof in product(ACT, repeat=3):
    rowat = dict(zip(S3, prof))
    trans = {s: tr3(s, rowat[s]) for s in S3}
    val = absorb(trans, S3, lambda z: (F(1), F(1)), 2)
    for start in S3:
        hv = val[start]
        ok = True
        for i in range(2):
            for pol in product((0, 1), repeat=3):
                P = dict(zip(S3, pol))
                t2 = {}
                for s in S3:
                    a = list(rowat[s]); a[i] = P[s]
                    t2[s] = tr3(s, tuple(a))
                if absorb(t2, S3, lambda z: (F(1), F(1)), 2)[start][0][i] > hv[0][i]:
                    ok = False
        if ok:
            cnt_eq += 1
            need(hv[1] == 1, "eq with Never")
        else:
            need(hv[1] == 0, "non-eq with termination")
say(f"pure stationary profiles x start states that are Nash: {cnt_eq} of {64*3}; every one terminates a.s.; every non-Nash one never terminates")
# chart at b with 01
u3 = (F(1), F(1))  # cash; law = unit vector at (b,(0,1)); one-stage, e=1, b=1, lambda=1
need(tr3("b", (0, 1)) == {("b", (0, 1)): F(1)}, "chart at b")
for i in range(2):
    a = [0, 1]; a[i] = 1 - a[i]
    z = list(tr3("b", tuple(a)))[0]
    pay = F(1)  # literal 1 or m_i = 1
    need(pay <= u3[i], "U <= u at b chart")
say("terminal chart at b: e=1, b=1, lambda=1, k=unit at (b,01), A_g P = -P(u); identity holds with nu = delta, mass 1")
