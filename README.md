# The sign of the one-loop vacuum energy in gauged maximal supergravity

**Arhan Canli** (Quantavane). Preprint, version 1.0, December 2026: [`paper/main.pdf`](paper/main.pdf). Not peer reviewed.

Maximal supergravity in four dimensions can be gauged in many ways. Some of these theories have classical vacua with zero vacuum energy and no supersymmetry left. The first quantum correction to the energy of such a vacuum is finite. In all known examples it came out negative, in general by numerical evaluation. The question is whether this is always so.

**Theorem.** Consider a gauged maximal supergravity in four dimensions that has an action, at a classical Minkowski vacuum with all supersymmetry broken.
1. The mass-squared operator on the 2^8 states is at most a two-body operator. Hence Str M² = Str M⁴ = Str M⁶ = 0.
2. Suppose that a torus of rank four in SU(8) leaves the fermion shifts invariant and that its four neutral vectors are massless, as at all Cremmer-Scherk-Schwarz vacua and at every vacuum with an unbroken U(1)⁴ that acts faithfully on the gravitini. Then the squared masses are the squares of sums of charge vectors, any three charges lie in a Euclidean plane, and the Gram matrix is that of four plane vectors or that of the SO*(8) moduli space.
3. If in addition there is no tachyon, the one-loop vacuum energy is strictly negative.

Part 3 is proved by hand for plane vectors. In the second case it is **computer-assisted**: a compact part of the parameter space is covered with interval arithmetic by two independent programs.

## What was known, and what is added
- Dall'Agata and Zwirner ([arXiv:1205.4711](https://arxiv.org/abs/1205.4711)) proved Str M² = Str M⁴ = 0 at all classical Minkowski vacua. They proved Str M⁶ = 0 under two assumptions (an unbroken U(1), and masses given by charges), gave the mass formula with charges, found the negative sign numerically in their examples, and asked for a general proof.
- Catino, Dall'Agata, Inverso and Zwirner ([arXiv:1307.4389](https://arxiv.org/abs/1307.4389)) found the six-parameter family of vacua of the SO*(8) gauging, its limits, and a vacuum with SO(3)×SO(3) symmetry, and checked the sign numerically.
- The vacua of Cremmer, Scherk and Schwarz are from 1979.
- For M-theory on flat manifolds Aparici, Basile, Valeixo Bento and Montero ([arXiv:2610.27058](https://arxiv.org/abs/2610.27058)) proved in October 2026 that the one-loop energy is never positive. For flat compactifications the result on the sign is theirs.
- Bedroya, Patino and Steinhardt ([arXiv:2612.35612](https://arxiv.org/abs/2612.35612), [arXiv:2612.35638](https://arxiv.org/abs/2612.35638)) derived in December 2026 bounds on the slope and curvature of Scherk-Schwarz potentials on a circle from thermodynamics. The sign at the vacua considered here does not follow from them.
- Added here: the two-body theorem and with it Str M⁶ = 0 without these assumptions, the classification in part 2, and the proof of the sign in part 3.

The paper also has a formula for Str M⁸ on the second family with a lower bound, an exact treatment of the vacuum with SO(3)×SO(3) symmetry, and an example of a spectrum of charges with no tachyon, vanishing supertraces and *positive* energy. So the constraints of the gauging are needed for the sign. We do not know a gauging with that spectrum.

## What is not proved
- The sign at vacua where the unbroken torus has rank less than four, except for the single vacuum with SO(3)×SO(3) symmetry.
- That the neutral vectors in part 2 are always massless. This is assumed.
- A proof by hand of the inequality for the second type of Gram matrix.
- Anything about gaugings without an action, higher loops, or massive string and Kaluza-Klein states.

## Programs
| Program | What it does | Does the proof depend on it? |
|---|---|---|
| `first.cpp` | interval arithmetic in double precision, own code | yes, part 3, second case |
| `second.cpp` | the same statement with another formula, other error bounds, and the ball arithmetic library Arb | yes, part 3, second case |
| `run_job.py`, `combine.py` | run all parts; one last line is the logical AND of all parts of both programs | |
| `check_points.py` | bounds of both programs against 50-digit values of the plain sum | no |
| `identities_forms.py`, `identities_matrices.py` | the tensor identities of the two-body theorem at random tensors, exactly | no |
| `vacuum_so62.py` | the theorem at a known vacuum, in integers | no |
| `torus_formulas.py` | the formulas in the proof of part 2 for random data | no |
| `examples.py` | the numbers in the last section and the constants in the proof by hand | no |

How to run them is described in `programs/README.txt`. The workflow *Checks* runs the short programs, the workflow *Interval computations* runs both long programs in 16 jobs, about five core hours together. The complete run of 23 December 2026 certified all parts of both programs, with 19 876 525 and 20 577 758 boxes (three-charge case included).

## Status
Not peer reviewed, and nobody outside the project has checked it. The proofs have not been formalized in a proof assistant. AI tools were used for assistance in all parts of this work: finding and writing the proof, the programs, the literature search, the internal checks and the text. The author takes responsibility for the content.

## Licence
Copyright (c) 2026 Arhan Canli (Quantavane). Text: CC BY 4.0 (`LICENSE`). Programs: MIT (`LICENSE-CODE`).
