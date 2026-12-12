"""Exact checks of the occupation identity of the main theorem on small games with one live
state (the table of the section Examples).

For each example we build, from an (approximate)
equilibrium, the raw block charts of the necessity proof: source u = (B(h), c(h)), terminal
subdistribution tau, return labels v = (B(h'), c(h')).  We then check:
  * the operator identity A_g P = b^{-1}(int P dC - P(u)) against the summary formula
    (drift d, radial measure M, killing lambda) of the operator  [floats];
  * the drift equation (drift) exactly;
  * the occupation identity  int A_g P dnu = -P(q)  for random polynomials, exactly;
  * the defects (Z - u, U_i - u_i), the debt bound, the energy bound (N.2);
  * the total mass against the bound 1 + tr Cov_pi(R_Z) that the
    identity itself implies (tests P = 1 and P = |x|^2).
"""
import itertools, math, random
from fractions import Fraction as F

rng = random.Random(2026)

def vec_add(a, b): return [x + y for x, y in zip(a, b)]
def vec_sub(a, b): return [x - y for x, y in zip(a, b)]
def vec_scale(c, a): return [c * x for x in a]
def norm2(a): return sum(x * x for x in a)

def rand_poly(dim, deg=3, terms=6):
    P = []
    for _ in range(terms):
        mon = [0] * dim
        for _ in range(rng.randint(0, deg)):
            mon[rng.randrange(dim)] += 1
        P.append((F(rng.randint(-5, 5)), tuple(mon)))
    return P

def peval(P, x):
    s = F(0) if isinstance(x[0], F) else 0.0
    for c, mon in P:
        t = c if isinstance(x[0], F) else float(c)
        for xi, m in zip(x, mon):
            t = t * xi ** m
        s += t
    return s

def pgrad(P, x):
    g = []
    for j in range(len(x)):
        s = 0.0
        for c, mon in P:
            if mon[j] == 0: continue
            t = float(c) * mon[j]
            for i, (xi, m) in enumerate(zip(x, mon)):
                t *= xi ** (m - 1 if i == j else m)
            s += t
        g.append(s)
    return g

class Chart:
    def __init__(self, u, tau, ret):
        # u: list of Fractions; tau: dict mark -> (prob, R_z); ret: list of (prob, v)
        self.u, self.tau, self.ret = u, tau, ret
        self.e = sum((p for p, _ in tau.values()), F(0))
        self.b = self.e + sum((p * norm2(vec_sub(v, u)) for p, v in ret), F(0))
        tot = self.e + sum((p for p, _ in ret), F(0))
        assert tot == 1, tot
    def Z(self):
        z = [F(0)] * len(self.u)
        for p, R in self.tau.values(): z = vec_add(z, vec_scale(p, R))
        for p, v in self.ret: z = vec_add(z, vec_scale(p, v))
        return z
    def k(self): return {m: p / self.b for m, (p, _) in self.tau.items()}
    def lam(self): return self.e / self.b
    def d(self):
        z = [F(0)] * len(self.u)
        for p, v in self.ret: z = vec_add(z, vec_scale(p, vec_sub(v, self.u)))
        return vec_scale(1 / self.b, z)
    def A_exact(self, P):
        return (sum((p * peval(P, v) for p, v in self.ret), F(0)) - peval(P, self.u)) / self.b
    def A_summary(self, P):
        u = [float(x) for x in self.u]
        g = pgrad(P, u)
        val = sum(gi * float(di) for gi, di in zip(g, self.d()))
        for p, v in self.ret:
            D = [float(x) for x in vec_sub(v, self.u)]
            l = math.sqrt(sum(x * x for x in D))
            if l == 0: continue
            w = [x / l for x in D]
            mass = float(p) * l * l / float(self.b)   # M = pushforward of |Delta|^2 C / b
            up = [ui + l * wi for ui, wi in zip(u, w)]
            integrand = (peval(P, up) - peval(P, u) - l * sum(gi * wi for gi, wi in zip(g, w))) / (l * l)
            val += mass * integrand
        return val - float(self.lam()) * peval(P, u)
    def drift_check(self):
        lhs = self.d()
        Zu = vec_scale(1 / self.b, vec_sub(self.Z(), self.u))
        rhs = vec_add(Zu, vec_scale(self.lam(), self.u))
        for m, (p, R) in self.tau.items():
            rhs = vec_sub(rhs, vec_scale(p / self.b, R))
        return lhs == rhs

def atom_A(P, Rdag): return -peval(P, Rdag)

def check_example(name, charts_weights, atom_mass, Rdag, q, marks_R, pi, nplayers, R, extra=None):
    print('=' * 70)
    print(name)
    dim = len(q)
    # drift and operator identities on each chart
    for c, w in charts_weights:
        assert c.drift_check(), 'drift equation fails'
        for _ in range(3):
            P = rand_poly(dim)
            ex, sm = float(c.A_exact(P)), c.A_summary(P)
            assert abs(ex - sm) < 1e-8 * (1 + abs(ex)), (ex, sm)
    print('  drift equation (exact) and A_g = b^{-1}(int P dC - P(u)) (float) hold on all charts')
    worst = 0
    for _ in range(40):
        P = rand_poly(dim)
        lhs = sum((w * c.A_exact(P) for c, w in charts_weights), F(0)) + atom_mass * atom_A(P, Rdag)
        rhs = -peval(P, q)
        worst = max(worst, abs(lhs - rhs))
    print('  occupation identity, 40 random cubic polynomials: max |lhs-rhs| =', worst)
    mass = sum((w for _, w in charts_weights), F(0)) + atom_mass
    Rs = [marks_R[z] for z in pi]
    trcov = sum((pi[z] * norm2(vec_sub(marks_R[z], q)) for z in pi), F(0))
    print('  mass of nu =', mass, '=', float(mass), '; bound 1+trCov =', 1 + trcov, '=', float(1 + trcov),
          '; 2+nR^2 =', 2 + nplayers * R * R)
    for z in pi:
        kz = sum((w * c.k().get(z, F(0)) for c, w in charts_weights), F(0)) + (atom_mass if z == 'dag' else 0)
        assert kz == pi[z], (z, kz, pi[z])
    print('  int k_z dnu = pi_z for every mark (exact)')
    if extra: extra()

# ---------------------------------------------------------------------------------
# Example A: Flesch-Thuijsman-Vrieze 3-player quitting game, cyclic equilibrium.
# Player k quits alone: rFTV[k]; two or more quit: 0; Never: 0.  Phase k: player k quits w.p. x_k.
rFTV = {1: [F(1), F(3), F(0)], 2: [F(0), F(1), F(3)], 3: [F(3), F(0), F(1)]}
MARKS = ['z1', 'z2', 'z3', 'zmulti', 'dag']
def Rvec(cash, mark):
    return list(cash) + [F(1) if m == mark else F(0) for m in MARKS]
marksR = {'z1': Rvec(rFTV[1], 'z1'), 'z2': Rvec(rFTV[2], 'z2'), 'z3': Rvec(rFTV[3], 'z3'),
          'zmulti': Rvec([F(0)] * 3, 'zmulti'), 'dag': Rvec([F(0)] * 3, 'dag')}

def ftv_profile(x):
    """Honest values V_k, laws c_k, best-reply values B_k (k = 1,2,3) for the periodic profile
    in which at phase k only player k quits, with probability x[k]."""
    # honest: V_k = x_k r^k + (1-x_k) V_{k+1}
    def solve_cycle(own):  # own[k] = (vector) ; returns V with V_k = x_k own_k + (1-x_k) V_{k+1}
        a = {k: x[k] for k in (1, 2, 3)}
        # V1 = a1 o1 + (1-a1)(a2 o2 + (1-a2)(a3 o3 + (1-a3) V1))
        nxt = {1: 2, 2: 3, 3: 1}
        V = {}
        for k in (1, 2, 3):
            k2, k3 = nxt[k], nxt[nxt[k]]
            num = vec_add(vec_scale(a[k], own[k]), vec_scale((1 - a[k]) * a[k2], own[k2]))
            num = vec_add(num, vec_scale((1 - a[k]) * (1 - a[k2]) * a[k3], own[k3]))
            den = 1 - (1 - a[k]) * (1 - a[k2]) * (1 - a[k3])
            V[k] = vec_scale(1 / den, num)
        return V
    own = {k: Rvec(rFTV[k], 'z%d' % k) for k in (1, 2, 3)}
    Vaug = solve_cycle(own)  # augmented honest: cash = V, law = c
    # best reply of player i: MDP over phases, pure phase-stationary policies suffice
    nxt = {1: 2, 2: 3, 3: 1}
    B = {k: [None] * 3 for k in (1, 2, 3)}
    for i in (1, 2, 3):
        best = None
        for pol in itertools.product([0, 1], repeat=3):  # 1 = quit at that phase
            # value W_k = immediate + cont * W_{k+1}; solve the 3-cycle
            imm, cont = {}, {}
            for k in (1, 2, 3):
                if k == i:   # i is the scheduled mixer
                    if pol[k - 1]: imm[k], cont[k] = rFTV[i][i - 1], F(0)
                    else: imm[k], cont[k] = F(0), F(1)
                else:
                    if pol[k - 1]:  # quit: if scheduled k also quits (x_k) two quit -> 0
                        imm[k], cont[k] = (1 - x[k]) * rFTV[i][i - 1], F(0)
                    else:
                        imm[k], cont[k] = x[k] * rFTV[k][i - 1], 1 - x[k]
            W = {}
            for k in (1, 2, 3):
                k2, k3 = nxt[k], nxt[nxt[k]]
                num = imm[k] + cont[k] * (imm[k2] + cont[k2] * imm[k3])
                den = 1 - cont[k] * cont[k2] * cont[k3]
                W[k] = num / den if den != 0 else F(0)  # den = 0: never terminates, payoff 0
            if best is None: best = W
            else: best = {k: max(best[k], W[k]) for k in (1, 2, 3)}
        for k in (1, 2, 3): B[k][i - 1] = best[k]
    return Vaug, B

def ftv_example(x, label):
    Vaug, B = ftv_profile(x)
    nxt = {1: 2, 2: 3, 3: 1}
    X = {k: B[k] + Vaug[k][3:] for k in (1, 2, 3)}   # X(h) = (B(h), c(h))
    charts = {}
    gam_tot = F(0)
    Ucheck = True
    for k in (1, 2, 3):
        u = X[k]
        tau = {'z%d' % k: (x[k], marksR['z%d' % k])}
        ret = [(1 - x[k], X[nxt[k]])]
        c = Chart(u, tau, ret)
        charts[k] = c
        # deviation values U_i (one-stage block; unsupported quit -> literal terminal payoff)
        for i in (1, 2, 3):
            if i == k:
                opts = []
                if x[k] > 0: opts.append(rFTV[k][i - 1])
                else: opts.append(rFTV[k][i - 1])          # unsupported quit: literal terminal
                if x[k] < 1: opts.append(X[nxt[k]][i - 1])
                else: opts.append(F(0))                     # unsupported continue: m_i(t) = 0
                U = max(opts)
            else:
                U = max((1 - x[k]) * rFTV[i][i - 1], x[k] * rFTV[k][i - 1] + (1 - x[k]) * X[nxt[k]][i - 1])
            if U > u[i - 1]: Ucheck = False
    # occupation weights: phase sequence 1,2,3,1,...; survival probs
    surv = {1: F(1)}
    s2 = 1 - x[1]; s3 = s2 * (1 - x[2]); cyc = s3 * (1 - x[3])
    tot = {1: 1 / (1 - cyc), 2: s2 / (1 - cyc), 3: s3 / (1 - cyc)}
    cw = [(charts[k], tot[k] * charts[k].b) for k in (1, 2, 3)]
    # debts gamma = u - Z (cash), expected total
    debt = sum((tot[k] * sum(vec_sub(charts[k].u, charts[k].Z())[:3], F(0)) for k in (1, 2, 3)), F(0))
    eps = max(B[1][i] - Vaug[1][i] for i in range(3))
    pi = {'z1': Vaug[1][3], 'z2': Vaug[1][4], 'z3': Vaug[1][5]}
    qtrue = Vaug[1]   # honest payoff and law
    q_used = X[1]     # X(h_0) = (B(h_0), c(h_0)); differs from q by <= eps in cash
    def extra():
        print('  x =', x, '; root regret eps =', eps, '; honest payoff', [str(v) for v in Vaug[1][:3]])
        print('  B at phases:', {k: [str(v) for v in B[k]] for k in (1, 2, 3)})
        print('  U_i <= u_i on all charts:', Ucheck, '; expected total debt sum_i,j gamma =', debt,
              '<= n eps =', 3 * eps, ':', debt <= 3 * eps)
        Eb = sum((w for _, w in cw), F(0))
        print('  E sum b =', float(Eb), '<= 2 + nR^2 + 2nR eps =', float(2 + 3 * 9 + 2 * 3 * 3 * eps), ':',
              Eb <= 2 + 27 + 18 * eps)
        # identity is exact at X(h_0); distance of X(h_0) from the honest target
        print('  |X(h_0) - q_eps| =', float(math.sqrt(norm2(vec_sub(q_used, qtrue)))))
    check_example('Example A (%s): FTV 3-player quitting game, D empty' % label, cw, F(0),
                  marksR['dag'], q_used, marksR, pi, 3, 3, extra)

ftv_example({1: F(1, 2), 2: F(1, 2), 3: F(1, 2)}, 'exact cyclic equilibrium')
ftv_example({1: F(1, 2), 2: F(11, 20), 3: F(9, 20)}, 'perturbed profile, positive regret')

# ---------------------------------------------------------------------------------
# Example B: two-player stationary quitting equilibrium, x = y = 1/2.
MB = ['q1', 'q2', 'q12', 'dag']
def RB(cash, mark): return list(cash) + [F(1) if m == mark else F(0) for m in MB]
mR = {'q1': RB([F(1), F(1, 2)], 'q1'), 'q2': RB([F(1, 2), F(1)], 'q2'), 'q12': RB([F(0), F(0)], 'q12'),
      'dag': RB([F(0), F(0)], 'dag')}
piB = {'q1': F(1, 3), 'q2': F(1, 3), 'q12': F(1, 3)}
qB = [F(1, 2), F(1, 2), F(1, 3), F(1, 3), F(1, 3), F(0)]
cB = Chart(qB, {'q1': (F(1, 4), mR['q1']), 'q2': (F(1, 4), mR['q2']), 'q12': (F(1, 4), mR['q12'])},
           [(F(1, 4), qB)])
# occupation: sum_j (1/4)^j b
check_example('Example B: two-player stationary quitting equilibrium', [(cB, cB.b * F(4, 3))], F(0),
              mR['dag'], qB, mR, piB, 2, 1)

# ---------------------------------------------------------------------------------
# Example C: one player, Q -> reward 0 (mark z), C -> back to t.  Quit w.p. 1/2 at stage 1, then C forever.
MC = ['z', 'dag']
def RC(cash, mark): return list(cash) + [F(1) if m == mark else F(0) for m in MC]
mC = {'z': RC([F(0)], 'z'), 'dag': RC([F(0)], 'dag')}
qC = [F(0), F(1, 2), F(1, 2)]
c0 = Chart(qC, {'z': (F(1, 2), mC['z'])}, [(F(1, 2), mC['dag'])])
check_example('Example C: half termination, half Never (zero-safe atom with mass 1/2)', [(c0, c0.b)], F(1, 2),
              mC['dag'], qC, mC, {'z': F(1, 2), 'dag': F(1, 2)}, 1, 1)

# Example D: Never-only: C -> t, Q -> reward -1.  nu = delta_atom.
mD = {'z': RC([F(-1)], 'z'), 'dag': RC([F(0)], 'dag')}
check_example('Example D: only Never approachable', [], F(1), mD['dag'], mD['dag'], mD, {'z': F(0), 'dag': F(1)}, 1, 1)

# Example E: immediate pure termination: Q -> +1 (one player). nu = delta_g, g pure killing at R_z.
mE = {'z': RC([F(1)], 'z'), 'dag': RC([F(0)], 'dag')}
cE = Chart(mE['z'], {'z': (F(1), mE['z'])}, [])
check_example('Example E: immediate deterministic termination', [(cE, cE.b)], F(0), mE['dag'], mE['z'], mE,
              {'z': F(1), 'dag': F(0)}, 1, 1)
