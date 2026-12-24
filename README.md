# The sign of the one-loop vacuum energy in gauged maximal supergravity, and a family of flat vacua

**Arhan Canli** (Quantavane). Preprint, version 2.1, 24 December 2026: [`paper/main.pdf`](paper/main.pdf). Not peer reviewed.

Maximal supergravity in four dimensions can be gauged in many ways. Some of these theories have classical vacua with zero vacuum energy and no supersymmetry left. The first quantum correction to the energy of such a vacuum is finite. In all known examples it came out negative, in general by numerical evaluation. The question is whether this is always so.

**Theorem.** Consider a gauged maximal supergravity in four dimensions that has an action, at a classical Minkowski vacuum with all supersymmetry broken.
1. The mass-squared operator on the 2^8 states is at most a two-body operator. Hence Str M² = Str M⁴ = Str M⁶ = 0.
2. Suppose that a torus of rank four in SU(8) leaves the fermion shifts invariant, as at all Cremmer-Scherk-Schwarz vacua and at every vacuum with an unbroken U(1)⁴ that acts faithfully on the gravitini. Then its four neutral vectors are massless, the squared masses are the squares of sums of charge vectors, any three charges lie in a Euclidean plane, and the Gram matrix is that of four plane vectors or that of the SO*(8) moduli space.
3. The assumption of part 2 holds if there is one unbroken U(1) with charges ±w₁, ..., ±w₄ of the gravitini such that all w are non-zero and different in absolute value, no sum ±w₁±w₂±w₃±w₄ vanishes, and at most one relation 2w_m = ±w_n±w_q (three different indices) holds.
4. If in addition to 2 or 3 there is no tachyon, the one-loop vacuum energy is strictly negative.

For plane vectors, which include all Cremmer-Scherk-Schwarz vacua, the sign in part 4 follows from a known theorem on conditionally positive definite functions (C. A. Micchelli, 1986, see below); the paper also has the short argument. In the second case the proof is **computer-assisted**: a compact part of the parameter space is covered with interval arithmetic by two independent programs.

**A family beyond the method.** If the sum ±w₁±w₂±w₃±w₄ vanishes, part 2 can fail. The paper gives an explicit family of flat vacua with a coupling parameter y ≥ 0 and moduli, no tachyon and all supersymmetry broken, at which no torus of rank four leaves the shifts invariant. Its masses are given in closed form, and a direct proof shows that the one-loop vacuum energy of the four-dimensional theory is strictly negative on the whole family.
- **The point y = 0 is known.** It is the reduction on a circle of the five-dimensional vacuum M4 of Dall'Agata, Inverso and Partipilo ([arXiv:2101.04149](https://arxiv.org/abs/2101.04149), Tables 7 and 18).
- **For y > 0 we have not found this family in the literature.** The paper says what was searched. The thesis of R. Costantini (Padova, 2024) on vacua of maximal supergravity in four dimensions could not be opened; its public abstract names no vacuum.

## What was known, and what is added
- Dall'Agata and Zwirner ([arXiv:1205.4711](https://arxiv.org/abs/1205.4711)) proved Str M² = Str M⁴ = 0 at all classical Minkowski vacua. They proved Str M⁶ = 0 under two assumptions (an unbroken U(1), and masses given by charges), gave the mass formula with charges, found the negative sign in their examples with partial analytical arguments and by numerical evaluation, and asked for a general proof. In sections 4 and 5 they ask whether the two assumptions can be proven or have counterexamples; part 3 is about this question.
- Catino, Dall'Agata, Inverso and Zwirner ([arXiv:1307.4389](https://arxiv.org/abs/1307.4389)) found the six-parameter family of vacua of the SO*(8) gauging, its limits, and a vacuum with SO(3)×SO(3) symmetry, and checked the sign numerically. Their section 5 shows that the mass formula with charges fails when gravitino charges are equal in pairs.
- The vacua of Cremmer, Scherk and Schwarz are from 1979.
- C. A. Micchelli (Constr. Approx. 2 (1986) 11-22, Theorem 2.1 and p. 21) proved a theorem on conditionally positive definite functions, for the interpolation of scattered data. It contains the inequality behind the sign for plane vectors, and for four charges in any Euclidean space. For the sign at these vacua we add only that the theorem applies to the supertrace. Versions 1.0 and 2.0 did not know it.
- For M-theory on flat manifolds Aparici, Basile, Valeixo Bento and Montero ([arXiv:2610.27058](https://arxiv.org/abs/2610.27058)) proved in October 2026 that the one-loop energy is never positive. For flat compactifications the result on the sign is theirs. Dall'Agata and Zwirner ([arXiv:2507.02339](https://arxiv.org/abs/2507.02339)) had found it negative in all their examples of flat manifolds.
- Bedroya, Patino and Steinhardt ([arXiv:2612.35612](https://arxiv.org/abs/2612.35612), [arXiv:2612.35638](https://arxiv.org/abs/2612.35638)) derived in December 2026 bounds on the slope and curvature of Scherk-Schwarz potentials on a circle from thermodynamics. The sign at the vacua considered here does not follow from them.
- Added here: the two-body theorem and with it Str M⁶ = 0 without these assumptions, the classification in part 2, its extension in part 3, the proof of the sign in part 4 for the second type of Gram matrix, and the family with the proof of its sign.
- Part 3 brings no known vacuum under the theorem: at all known vacua to which it applies, a torus of rank four was known before. The gain is for gaugings that have not been studied yet.

The paper also has a formula for Str M⁸ on the second family with a lower bound, an exact treatment of the vacuum with SO(3)×SO(3) symmetry, and an example of a spectrum of charges with no tachyon, vanishing supertraces and *positive* energy. So the constraints of the gauging are needed for the sign. We do not know a gauging with that spectrum.

## What is not proved
- The sign at vacua with other unbroken symmetry: some w = 0, two w equal up to sign, a vanishing sum ±w₁±w₂±w₃±w₄, or two or more relations 2w_m = ±w_n±w_q. Exceptions with a proof are the vacuum with SO(3)×SO(3) symmetry and the family above.
- A proof by hand of the inequality for the second type of Gram matrix.
- Anything about gaugings without an action, higher loops, or massive string and Kaluza-Klein states. At y = 0 the states on the circle are not included.

## Programs
| Program | What it does | Does the proof depend on it? |
|---|---|---|
| `first.cpp` | interval arithmetic in double precision, own code | yes, part 4, second case |
| `second.cpp` | the same statement with another formula, other error bounds, and the ball arithmetic library Arb | yes, part 4, second case |
| `run_job.py`, `combine.py` | run all parts; one last line is the logical AND of all parts of both programs | |
| `check_points.py` | bounds of both programs against 50-digit values of the plain sum | no |
| `exact1.py` | the family: constraints, V = 0, dV = 0 as polynomial identities in all parameters | yes, the family |
| `exact2.py`, `exact3.py` | the family: all masses as polynomial identities, from the 56-dimensional formalism and from the formulas of the paper | yes, the family (one of the two is enough) |
| `oneloop.py` | the identity behind the sign on the family, supertraces, the comparison with the five-dimensional vacuum, values of the energy | yes, the identity (it can also be checked by hand) |
| `second_sl8.py` | the family at one point of its moduli for all y, in another basis; independent code | no |
| `neutral_check.py`, `cases_check.py` | the component formulas and the case distinction in the proof that the neutral vectors are massless, in integers | no |
| `r4_check.py`, `charges_check.py` | the same for part 3 | no |
| `identities_forms.py`, `identities_matrices.py` | the tensor identities of the two-body theorem at random tensors, exactly | no |
| `vacuum_so62.py` | the theorem at a known vacuum, in integers | no |
| `torus_formulas.py` | the formulas in the proof of part 2 for random data | no |
| `examples.py` | the numbers in the last section and the constants in the proof by hand | no |

How to run them is described in `programs/README.txt`. The workflow *Checks* runs the short programs, the workflow *Interval computations* runs both long programs in 16 jobs, about five core hours together. The complete run of 23 December 2026 certified all parts of both programs, with 19 876 525 and 20 577 758 boxes (three-charge case included).

## Version history
- **2.1 (24 December 2026).** Micchelli's theorem of 1986 is credited for the sign at plane vectors, which versions 1.0 and 2.0 presented as new. The theorems, their numbers, the proofs and the programs are unchanged.
- **2.0 (December 2026).** The neutral vectors in part 2 are proved to be massless; version 1.0 assumed it. New: part 3 (one unbroken U(1)), and the family of vacua with the proof of its sign. More credit to earlier work. The other proofs and the interval programs are unchanged.
- **1.0 (23 December 2026).** First version.

## Status
Not peer reviewed, and nobody outside the project has checked it. The proofs have not been formalized in a proof assistant. AI tools were used for assistance in all parts of this work: finding and writing the proof, the programs, the literature search, the internal checks and the text. The author takes responsibility for the content.

## Licence
Copyright (c) 2026 Arhan Canli (Quantavane). Text: CC BY 4.0 (`LICENSE`). Programs: MIT (`LICENSE-CODE`).
