# Code

Ten Python 3 programs for the text "Continuation Resets in Recursive Stochastic Games". The statements of the
text are established by its proofs; the programs check finite instances. No program uses the network or writes a
file; each only prints. The saved output of each program is in `outputs/`, under the name of the program, as
produced by the commands below with Python 3.11 on a Windows 11 machine.

Run every command from this folder. On Windows the printed lines end with CRLF, while the saved outputs have LF line
endings; compare with `diff --strip-trailing-cr`.

| program | packages | run time | checks with |
|---|---|---|---|
| `verify_regeneration.py` | standard library | under 1 second | `assert` |
| `verify_occupation.py` | standard library | about 2 seconds | `assert` |
| `verify_purity.py` | standard library | about 1 second | `assert` |
| `examples_exact.py` | standard library | about 5 seconds | exceptions |
| `examples_more.py` | standard library | under 1 second | exceptions |
| `small_games.py` | standard library | about 1 second | `assert` |
| `return_condition_test.py` | standard library | about 5 seconds | printed counts |
| `mass_identity.py` | standard library | under 1 second | `assert` |
| `security_grid.py` | `numpy` | about 20 seconds | printed comparison |
| `security_grid_positive.py` | `numpy` | about 20 seconds | printed comparison |

Programs whose checks are `assert` statements must not be run with `python -O` or with `PYTHONOPTIMIZE` set: the
assertions would then be skipped and the programs would print their lines whatever the data. (The command
`python3 -I -B` ignores that variable.) `examples_exact.py` and `examples_more.py` raise an exception on a failed
check and are not affected by `-O`.

Section and statement names below are those of the text: Proposition "Two credits at one state" (the signed game),
Proposition "Raw block charts need not form a semialgebraic set" (the countdown game), Proposition "Three traps", the
table "Small games with one live state", the lemmas "Uniform geometric tail" and "Mass", and the appendix on
security values.

## verify_regeneration.py

Command: `python3 -I -B verify_regeneration.py` (under 1 second, standard library).

Checks, in exact rational arithmetic, the game with two credits at one state: the transition table and the
rewards (the same as in the text), that every row law is a probability; the security values (against all-zero
opponents nothing ends, and each player has an action at every state that avoids every mark negative for it, so
m = 0); the largest two-stage probability of staying in D = {s1, s2} (1/2 from both); the invariant proper subsets
({t}, {t, s1}, {t, s2}, none inside D, so the return condition holds); that the rows are neither single-controller
nor additive; the values and the law of the phase profile, by its own Gauss-Jordan elimination (expected values
entered as data); the Bellman equality and nonnegativity of the values at every node; and that every change of one
player's action from a prescribed row leads to t.

Does not check: the deviator's best reply by solving its decision problem (it relies on the argument of the text:
a deviation leads to t and then to the payoff 0, below every value); the charts, the measure or the identity
(see `verify_occupation.py` and `examples_exact.py`).

Relation to the first version: unchanged in every computing and printed line. The docstring now reads "Exact
standard-library check of the game with two credits at one state (section Examples).", and in one comment the
opponents' all-zero actions are now called "all-zero rows". The output is identical to the output recorded with the first
version, apart from line endings. Its last line contains the word "guards"; it refers to the change of row after a
deviation.

## verify_occupation.py

Command: `python3 -I -B verify_occupation.py` (about 2 seconds, standard library).

The two block charts of Proposition "Two credits at one state"(c) are entered by hand as data (sources, return
labels with their probabilities, terminal masses, visit counts); they agree with the charts derived from the game in
`examples_exact.py`. The program computes the energies 35/32 and 1/2 and the weights 35/16 and 1/4, checks that the
point-evaluation coefficients of the identity reduce to -1 at the target, checks the mark law (1/2, 1/2, 0), and
rechecks the identity on all 3003 monomials of degree at most 8 in the six coordinates.

Does not check: that the charts come from the game; that their forecast defect Z = u is zero (a chart with wrong
terminal masses but the same coefficients would pass the identity and fail only the check of the mark law); the
incentive condition U <= u; the radial form of the operator; the bound on the mass. `examples_exact.py` checks all
of these. The monomial loop adds nothing to the coefficient check. The printed phrase "signed measure identity"
refers to the signed list of coefficients; the measure itself is nonnegative.

Relation to the first version: unchanged in every computing and printed line; one word of the docstring now reads
"rechecked".

## verify_purity.py

Command: `python3 -I -B verify_purity.py` (about 1 second, standard library).

Checks the countdown game of Proposition "Raw block charts need not form a semialgebraic set": that joint quitting
is a one-shot equilibrium; for N = 1, ..., 64, the recursion of the waiting values, the one-shot equilibrium
condition at a waiting stage, e = 2^-N and the payoff part (1+2e, 1+2e, 1) of the source; on a grid of
probabilities k/8, that the probability of a mark other than H is zero exactly when the override probability is zero
and the two quit probabilities are equal and in {0, 1}; and the security values.

Does not check: the law coordinates; the selection of charts with all returns at v*, the closure argument and the
fact that the set of rates is not semialgebraic (the proof carries these); the statement for all N. One assertion,
`(1 - e) + e == 1`, is always true.

Relation to the first version: unchanged in every computing and printed line; the docstring now reads "Exact finite
check of the countdown game (raw block charts, section Examples)."

## examples_exact.py

Command: `python3 -I -B examples_exact.py` (about 5 seconds, standard library).

A separately written exact check of three examples, sharing no code with the three programs above; it rebuilds the
games from the text. For the game with two credits at one state: the return condition, the security values, the
honest values and laws at the four nodes, each deviator's exact best reply against the profile (by evaluating every
deterministic stationary policy of its finite decision problem on the honest nodes and the punished states, which is
optimal for the expected terminal payoff), the two block charts derived from the game with e, b, lambda, k, their
zero forecast defect and U <= u, the weights 2 and 1/2 times the energies, the identity with the radial form of the
operator on all 924 monomials of degree at most 6, the integrals of k and lambda, and the laws of all pure stationary
equilibria from t (two laws: never-ending play, and z2 for sure). For the countdown game: the security values, the
charts for N = 0, ..., 7 with all returns at v*, and charts with some returns credited at the source (whose summary
can coincide with that of another rate). For the three traps: the guard inequality for the row 11 at the payoff
level (1, 1), the 192 pairs of a pure stationary profile and a start state (the equilibria are exactly those that end
play almost surely), and the one-stage chart at b.

Does not check: the general statements; strategies that are not stationary on the listed nodes (the proofs cover
them); the embedding of the three traps beyond the fact that the states share the payoff level (1, 1).

## examples_more.py

Command: `python3 -I -B examples_more.py` (under 1 second, standard library). It reads two generic functions of
`examples_exact.py`, which must be in the same folder.

Checks that, in the game with two credits at one state, the stationary profile with rows 100, 110, 110 at t, s1, s2
and the same switch to all-zero rows is an exact Nash equilibrium (each deviator's exact best reply), with values
(7/3, 5/3, 1/3) and law (2/3, 1/3); and lists the pure stationary profiles of the countdown game with their payoffs
and whether each is an equilibrium from t.

Does not check: mixed stationary profiles.

## small_games.py

Command: `python3 -I -B small_games.py` (about 1 second, standard library).

Computes the entries of the table "Small games with one live state". Example A is row 2 ("FTV" stands for
Flesch, Thuijsman and Vrieze) and its perturbed profile row 3; examples B, C, D, E are rows 1, 4, 5, 6. For each, it
builds the raw block charts of the necessity proof from the profile (sources and labels are best-reply values and
conditional laws), checks the drift identity exactly and the agreement of the two forms of the operator (in floating
point), checks the identity exactly on 40 random cubic polynomials, prints the mass of the measure next to the bound
1 + tr Cov of the lemma on the mass and next to 2 + nR^2, and checks that the integral of k_z equals the law. For
example A it also checks U <= u on the charts, the debt bound and the energy bound.

Does not check: that the profiles of rows 1, 4 are equilibria (row 1 by indifference, row 4 because every outcome
pays 0, both by hand); the general theorem.

Relation to the check it comes from: the docstring was rewritten, and the constant of an earlier version of the
mass bound was removed from the computation and from the printed lines.

## return_condition_test.py

Command: `python3 -I -B return_condition_test.py` (about 5 seconds, standard library).

On 4000 random games with at most four states in D, compares exactly: a brute-force search for an invariant subset
of D; the recursion of decreasing sets; and the largest probability of staying in D for d stages; and checks the
bound theta^j for jd stages, j = 1, ..., 4. It prints the number of games with and without the return condition and
the number of disagreements (0).

Does not check: the lemma in general.

## mass_identity.py

Command: `python3 -I -B mass_identity.py` (under 1 second, standard library).

Checks, in exact arithmetic on 200 random finite charts with zero forecast defect, the formula of the operator on
|x|^2 used in the proof of the lemma on the mass, and evaluates the mass formula on two small examples (a game in which
two marks have the same reward, and the game of row 4 of the table).

Does not check: the lemma for charts with a defect, or for points of the closure (the proof covers them).

## security_grid.py and security_grid_positive.py

Commands: `python3 -I -B security_grid.py` and `python3 -I -B security_grid_positive.py` (about 20 seconds each;
they need `numpy`).

On 40 random games each (with different seeds and reward ranges), with one live state, a target player with two
actions and two independent punishers with two actions each, where every action profile either stays or ends play
with a reward for the target player, it compares the best stationary independent punishment (on a grid of the two
punishers' probabilities, with an exact best reply of the target player) with the supremum of C+ and the infimum of
C- computed on a grid of values. It prints each comparison and the largest discrepancy, which is the grid step 0.005.

Does not check: anything exactly; games with several live states; the proposition of the appendix, which is proved
in the text and does not use these programs.

## How these programs relate to the first version

`verify_regeneration.py`, `verify_occupation.py` and `verify_purity.py` came with the first version of the text.
The other seven were written separately, as further checks, and were cleaned for publication (docstrings, comments
and the name of one file that is read; in `examples_exact.py` one printed word and the removal of a line that wrote its
output to a file; in `small_games.py` the removal of an old constant). Programs of the first version that check
nothing stated in this text (an example on reachability by moves of a cycle, a binary game of an earlier version and
an abstract flow test) are left out.
