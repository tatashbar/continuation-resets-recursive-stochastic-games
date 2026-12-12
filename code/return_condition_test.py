"""Test the equivalences of the lemma on the uniform geometric tail (return condition).

For random finite games with live states {t} u D, joint pure rows at each state of D with
random supports over successors (t, D-states, or a terminal T), compare:
 (a) brute force: some nonempty S subset of D and a choice of one pure joint row per state of S
     whose support stays inside S;
 (b) the recursion D_0 = D, D_{j+1} = {s in D_j : some row has support inside D_j};
     condition holds iff the recursion reaches the empty set;
 (c) the maximal survival probability in D for |D| steps (finite-horizon MDP, pure rows suffice),
     computed exactly with Fractions; condition holds iff max over states < 1;
 (d) the claimed bound: survival for j*d steps <= theta^j, where theta = max d-step survival,
     checked for j = 1..4 by computing the exact max survival for j*d steps.
"""
import itertools, random
from fractions import Fraction as F

def rand_game(rng, d, nrows):
    # states 0..d-1 are D; successor labels: 't', 'T' (terminal), or an int in range(d)
    game = []
    for s in range(d):
        rows = []
        for _ in range(nrows):
            k = rng.randint(1, 3)
            succ = rng.sample(['t', 'T'] + list(range(d)), k)
            w = [rng.randint(1, 4) for _ in succ]
            tot = sum(w)
            rows.append({x: F(wi, tot) for x, wi in zip(succ, w)})
        game.append(rows)
    return game

def brute_invariant(game, d):
    for r in range(1, d + 1):
        for S in itertools.combinations(range(d), r):
            Sset = set(S)
            ok = all(any(all(isinstance(x, int) and x in Sset for x in row) for row in game[s]) for s in S)
            if ok:
                return True
    return False

def recursion_empty(game, d):
    Dj = set(range(d))
    while True:
        Dn = {s for s in Dj if any(all(isinstance(x, int) and x in Dj for x in row) for row in game[s])}
        if Dn == Dj:
            return len(Dj) == 0
        Dj = Dn

def max_survival(game, d, steps):
    v = [F(1)] * d  # survival for 0 steps
    for _ in range(steps):
        v = [max(sum((p * v[x] for x, p in row.items() if isinstance(x, int)), F(0)) for row in game[s]) for s in range(d)]
    return max(v) if d else F(0)

rng = random.Random(12345)
count = {'cond_true': 0, 'cond_false': 0}
bad = 0
for trial in range(4000):
    d = rng.randint(1, 4)
    nrows = rng.randint(1, 3)
    game = rand_game(rng, d, nrows)
    a = brute_invariant(game, d)
    b = not recursion_empty(game, d)
    theta = max_survival(game, d, d)
    c = (theta == 1)
    if not (a == b == c):
        bad += 1
        print('MISMATCH', trial, a, b, c, game)
    if not a:
        count['cond_true'] += 1
        for j in range(1, 5):
            sj = max_survival(game, d, j * d)
            if sj > theta ** j:
                bad += 1
                print('TAIL BOUND FAILS', trial, j, sj, theta ** j)
    else:
        count['cond_false'] += 1
print('trials with return condition true/false:', count)
print('mismatches or tail-bound failures:', bad)
