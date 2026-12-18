# Continuation Resets in Recursive Stochastic Games: A Characterization of Limiting Nash Outcomes under Regeneration

Tohid Atashbar. Version v1.0, 13 December 2026. Not yet peer reviewed.

Archived on Zenodo: https://doi.org/10.5281/zenodo.25139020 (all versions). Version 1.0: https://doi.org/10.5281/zenodo.25139021 .

## What this is

A paper (`paper/continuation_resets.pdf`, with its LaTeX source `paper/continuation_resets.tex`) and the programs
that check its finite instances, with their saved outputs.

- `paper/`: the paper and its source.
- `code/`: ten Python programs and `README.md`, which describes every program.
- `code/outputs/`: the saved output of each program.

## The question

In a finite recursive stochastic game, live stages pay nothing and each play is scored by the terminal outcome it
reaches, or by zero if it never ends. Actions and states are public, players randomize privately and independently,
there is no public randomizing device, and rewards may be signed. Which laws of terminal outcomes, never-ending play
included, are limits of the laws of ordinary Nash profiles whose regret at the initial state tends to zero?

## What is in the paper

1. Section 2. Precise definitions: the game, ordinary strategies and the criterion, security values, the return
   condition (from every live state other than the initial one, every joint policy reaches the initial state or ends
   play, with a uniform geometric tail), charts of one block of play between returns, their energy and normalized
   summaries, the compact graph of summaries, and the extra point for never-ending play.
2. Theorem 12. Under the return condition, a law is a limiting law if and only if some finite nonnegative measure on
   the graph satisfies one occupation identity for all polynomial tests; every solution has mass less than 2 + nR^2
   (Lemma 14). The identity returns the law exactly. Both directions are proved in full (Sections 4 and 5); the
   approximating profiles need no public randomization.
3. Section 6 (under the return condition). A strict polynomial separator for every law that is not limiting, and a
   procedure with a positive error when the graph has an effective semialgebraic description, which is established
   for blocks of bounded deterministic length. Nothing decides exact feasibility at zero error.
4. Section 7. Without the return condition: transfers between live states at a fixed payoff level, a bound on the
   expected number of moves between states that cannot be transferred to each other (Lemma 34), coarsenings of the
   payoff box and a smooth embedding of credits. Theorem 40 proves that every limiting law passes an occupation test
   at every coarsening, with a bound on the mass that depends only on the game and the coarsening. That passing all
   of them suffices is stated as a claim with an outline of proof; it is not proved.
5. Section 8. Examples: one equilibrium that uses two different credits at the same live state (with its measure),
   two games in which the tests exclude a law, a set of raw block charts that is not semialgebraic, a trivial
   illustration of Section 7, and a table of small games.
6. Appendix A. The security value against independent opponents: the fixed-point equation, the one-sided sets of
   Everett's method for a team of independent opponents, stationary punishers and algebraic values.

## What is known and is used as such

Characterizations of the same kind for payoffs are earlier work: the public repository
bocowgill-collaborations/uniform-nash-payoff-existence-in-finite-stochastic-games proves, for all finite stochastic
games with public states and actions, that a specified vector is a uniform Nash payoff if and only if finite
occupation balances of state-price points exist at every resolution (notes
archive/finite-price-balances-for-uniform-nash-existence.md, archive/full-game-ceiling-certificates.md and
archive/uniform-equilibrium-via-weighted-matching-of-continuation-prices.md, 10 and 11 December 2026), with a dual
form by piecewise polynomial certificates (archive/piecewise-full-game-certificates.md). Most devices of the proofs
are in notes of the same repository (labels for the terminal law and the quadratic variation of the law martingale,
the growth of unnormalized visit mass, the common return state with its geometric tail, deviations priced at the
security value of the actual successor, the extraction of a safe set from play that never ends, Gaussian smoothing,
the selection of one plan, classes of states with a bounded number of changes of class and a C^2 partition of unity,
finite certificates of nonexistence) and in the companion text "Identifying a Deviator in a Coalition"
(doi:10.5281/zenodo.25134286: the accounts, the zero-payoff profile from play that never ends, the security values
and punishments, the attribution rule and the cutoff with blame and punishment; its Corollary 11 relates the limits
of terminal payoffs to uniform equilibrium payoffs). Rare-event blame for one deviator is due to Alon, Gunby, He,
Shmaya and Solan (2024). The paper credits each of these where it is used. What is done here is the version for the
law of terminal marks, never-ending play included, with one normalized occupation identity whose solutions have
bounded mass, under a common return state and with complete proofs of both directions; without the return condition,
the necessity of a family of tests with a bound on the mass that depends only on the game and the coarsening; the
examples; and the proof for a team of independent opponents in Appendix A.

## Limits

- No existence result: the set of limiting laws may be empty, and nothing decides exact feasibility at zero error.
- Without the return condition only necessity is proved; sufficiency is a claim with an outline.
- The examples are small and their incentives are simple.
- The results concern unilateral deviations from Nash play at the initial state; the punishments are not subgame
  perfect.
- The attribution at the cut, the identification of the security values with the uniform minmax and the remark on
  uniform equilibria are quoted from the companion text, which is not peer reviewed either.
- The proofs are long; they were checked with AI assistance. The programs check finite instances only. The results
  have not yet been peer reviewed.

## How to check

Run every command from the folder `code/`. Do not use `python -O` for the programs whose checks are assertions
(see `code/README.md`).

- `python3 -I -B verify_regeneration.py` (under 1 second): the game with two credits at one state.
- `python3 -I -B verify_occupation.py` (about 2 seconds): its measure and identity, with the charts entered as data.
- `python3 -I -B verify_purity.py` (about 1 second): finite instances of the countdown game.
- `python3 -I -B examples_exact.py` (about 5 seconds): a separately written exact check of three examples.
- `python3 -I -B examples_more.py` (under 1 second): a stationary equilibrium of the first example and the pure
  stationary equilibria of the countdown game.
- `python3 -I -B small_games.py` (about 1 second): the table of small games.
- `python3 -I -B return_condition_test.py` (about 5 seconds): the lemma on the return condition on random games.
- `python3 -I -B mass_identity.py` (under 1 second): the formula behind the bound on the mass.
- `python3 -I -B security_grid.py` and `python3 -I -B security_grid_positive.py` (about 20 seconds each; they need
  `numpy`): a numerical comparison for Appendix A on a grid.

All other programs use only the standard library. `code/README.md` says what each program checks and what it does
not check. The saved outputs are in `code/outputs/`, with LF line endings; on Windows compare with
`diff --strip-trailing-cr`.

To build the paper, run `pdflatex continuation_resets.tex` three times in `paper/`. The reference list is written out
in the source, so no bibliography program is needed.

## How this work was carried out

The modeling work in this paper was carried out by the author with the use of two AI systems, Astra 6.2 (OpenAI)
and Claude Fable 5.2 (Anthropic), inside his own AI modeling tool, Economic Modeling Studio ("The Studio"),
https://github.com/tatashbar/Economic-Modeling-Studio, under the author's direction and step-by-step guidance; the
characterization, its proof strategy, the examples and the first version of the text and programs were obtained
mainly with Astra 6.2; Claude Fable 5.2 carried out separate checks of the proofs, the programs and the
credits to earlier work, and made the corrections that came out of the checks. See the section of that name in the
paper. The author has read the statements of the results and followed the overall structure of the proofs, but has not checked every argument line by line. The line-by-line verification was delegated to a second AI system, Claude Fable 5.2, which checked the arguments separately and corrected them where needed. The author is responsible for the content and for any errors.

The views expressed are those of the author and do not necessarily represent the views of the IMF, its Executive
Board, or IMF management.

## Licence

Paper, saved outputs and text: CC BY 4.0. Programs: MIT License. See `LICENSE`.

> This repository is part of my **experiments** with [my AI Studio](https://github.com/tatashbar/Economic-Modeling-Studio), using different AI models ([summary of all repositories](https://github.com/tatashbar/tatashbar/blob/main/REPOSITORIES.md)). I choose each problem, suggest how to attack it, and guide the work step by step. I follow the main reasoning, and accept it, reject it, or suggest another way. I usually do not read every line of the texts or the code, except in specific cases. So if you ask me later about a specific line, I will most probably need to go back and read it to refresh my memory. Any errors are mine. The results are not yet peer reviewed.
