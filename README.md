# The sign of the one-loop vacuum energy in gauged maximal supergravity, and a family of flat vacua

**Arhan Canli** (Quantavane). Preprint, version 3.1.2, 24 December 2026: [`paper/main.pdf`](paper/main.pdf). Not peer reviewed.

Maximal supergravity in four dimensions can be gauged in many ways. Some of these theories have classical vacua with zero vacuum energy and no supersymmetry left. The one-loop correction to the energy of such a vacuum is finite. In all known examples it came out negative, in general by numerical evaluation. Dall'Agata and Zwirner asked for a proof in 2012.

## Result
Consider a gauged maximal supergravity in four dimensions that has an action, at a classical Minkowski vacuum with all supersymmetry broken.
1. The mass-squared operator on the 2^8 states is at most a two-body operator. Hence Str M² = Str M⁴ = Str M⁶ = 0.
2. **Rank four.** If a torus of rank four in SU(8) leaves the fermion shifts invariant, the squared masses are the squares of sums of charge vectors, any three charges lie in a Euclidean plane, and the Gram matrix is that of four plane vectors or that of the SO*(8) moduli space.
3. **Rank three.** If the largest such torus has rank three, the vacuum belongs to one of two explicit families: the family of Section 7 with a real coupling parameter y, or a family with gravitino charges ±q₁, ±q₂, ±q₃, ±q₃ for three independent vectors in three-dimensional space.
4. **Sign.** If a torus of rank at least three leaves the shifts invariant and there is no tachyon, the one-loop vacuum energy of the four-dimensional theory is strictly negative.

"Torus" means a torus in SU(8) that leaves the shifts at the vacuum invariant, for example an unbroken U(1)³ of the gauge group that acts faithfully on the gravitini. A torus of the gauge group that is broken at the vacuum does not count. The exact statements are Theorems 1, 10 and 12 of the paper. Theorem 12 also covers a single U(1) whose charges satisfy at most one relation of a short list.

**How it is proved.** Parts 1 to 3 are proofs by hand, with one exception: for rank three the equations on which the case distinctions rest are taken from the constraints by a program (arithmetic modulo a prime, at random points). The constraints and masses of the two families are identities that are checked by exact computer algebra. For charges in a Euclidean space the sign follows from a theorem of C. A. Micchelli (1986) on conditionally positive definite functions. For the second type of Gram matrix in part 2 the proof is **computer-assisted**: a compact part of the parameter space is covered with interval arithmetic by two independent programs.

## What was known, and what is added
- **Two of the vacua are known in five dimensions.** Dall'Agata, Inverso and Partipilo ([arXiv:2101.04149](https://arxiv.org/abs/2101.04149), Tables 7, 18 and 19) found the vacua M4 and M5 of five-dimensional maximal supergravity. The point y = 0 of the family of Section 7 is M4 on a circle. The family with charges in space is M5 on a circle with a Scherk-Schwarz twist (numerical comparison at eight points). The twist is the step of Cremmer, Scherk and Schwarz (1979).
- **N = 4.** For flat vacua with N = 4 unbroken supersymmetry T. Trott ([arXiv:2608.04080](https://arxiv.org/abs/2608.04080), Section 8.4) gave a complete description of the perturbative structure in August 2026, from the consistency of scattering amplitudes. This is the closest earlier classification that we know. The limit q₃ = 0 of the family in space falls under it.
- Dall'Agata and Zwirner ([arXiv:1205.4711](https://arxiv.org/abs/1205.4711)) proved Str M² = Str M⁴ = 0 at all classical Minkowski vacua. They proved Str M⁶ = 0 under two assumptions (an unbroken U(1), and masses given by charges), gave the mass formula with charges, found the negative sign in their examples with partial analytical arguments and by numerical evaluation, and asked for a general proof.
- Catino, Dall'Agata, Inverso and Zwirner ([arXiv:1307.4389](https://arxiv.org/abs/1307.4389)) found the six-parameter family of vacua of the SO*(8) gauging and its limits, studied the moduli space of the vacuum with SO(3)×SO(3) symmetry that Dall'Agata and Inverso had found ([arXiv:1211.3414](https://arxiv.org/abs/1211.3414), Section 4), and checked the sign numerically. Their Section 5 shows that the mass formula with charges can fail.
- C. A. Micchelli (Constr. Approx. 2 (1986) 11-22, Theorem 2.1 and p. 21) proved the inequality behind the sign for charges in any Euclidean space. For these vacua we add only that the theorem applies to the supertrace.
- For M-theory on flat manifolds Aparici, Basile, Valeixo Bento and Montero ([arXiv:2610.27058](https://arxiv.org/abs/2610.27058)) proved in October 2026 that the one-loop energy is never positive. Dall'Agata and Zwirner ([arXiv:2507.02339](https://arxiv.org/abs/2507.02339)) had found it negative in all their examples of flat manifolds.
- Bedroya, Patino and Steinhardt ([arXiv:2612.35612](https://arxiv.org/abs/2612.35612), [arXiv:2612.35638](https://arxiv.org/abs/2612.35638)) derived in December 2026 bounds on Scherk-Schwarz potentials on a circle from thermodynamics. The sign at the vacua considered here does not follow from them.
- Added here: the two-body theorem and with it Str M⁶ = 0 without assumptions; the classification for tori of rank four and of rank three; the proof of the sign for the second type of Gram matrix and for the two families; the family of Section 7 for y ≠ 0, which we have not found in the literature. The paper says what was searched; the search is not complete, and two relevant theses (S. De Angelis, Padova, 2018; R. Costantini, Padova, 2024) could not be opened.

The paper also has a formula for Str M⁸ on the second family of Gram matrices, an exact treatment of the vacuum with SO(3)×SO(3) symmetry, and an example of a spectrum of charges with no tachyon, vanishing supertraces and *positive* energy. So the constraints of the gauging are needed for the sign. No vacuum with a torus of rank three or four has that spectrum.

## What is not proved
- **The sign at vacua whose largest invariant torus has rank two, one or zero.** For rank two there are 17 types of charges; it is not known in general which of them occur. Examples with a proof are the vacuum with SO(3)×SO(3) symmetry and the family of Section 7 at y = 0 with one more modulus. Further examples, with a computer-assisted proof, are in the later paper [quantavane-n8-flat-vacua](https://github.com/arhancanli/quantavane-n8-flat-vacua) (Theorems 3(d) and 4); at some of these vacua Str exp(-tM²) is negative for some t, so the positivity of this function, from which the sign is derived here, does not extend to all vacua. For rank one and zero not even the types are listed.
- A proof by hand of the inequality for the second type of Gram matrix.
- Anything about gaugings without an action, higher loops, or massive string and Kaluza-Klein states. For vacua that come from a circle the states on the circle are not included.

## Programs
| Program | What it does | Does the proof depend on it? |
|---|---|---|
| `rank_three.py` | tori of rank three: the 4 and 17 types of charges, every equation taken from the constraints (modulo a prime, at random points), the constraints and masses of the family in space for all parameters (exact), with controls that must fail | yes, for the family in space and for the equations |
| `first.cpp` | interval arithmetic in double precision, own code | yes, second type of Gram matrix |
| `second.cpp` | the same statement with another formula, other error bounds, and the ball arithmetic library Arb | yes, second type of Gram matrix |
| `run_job.py`, `combine.py` | run all parts; one last line is the logical AND of all parts of both programs | |
| `check_points.py` | bounds of both programs against 50-digit values of the plain sum | no |
| `exact1.py` | the family of Section 7: constraints, V = 0, dV = 0 as polynomial identities in all parameters | yes, this family |
| `exact2.py`, `exact3.py` | its masses as polynomial identities, from the 56-dimensional formalism and from the formulas of the paper | yes, this family (one of the two is enough) |
| `oneloop.py` | the identity behind the sign on this family, supertraces, the comparison with the five-dimensional vacuum, values of the energy | yes, the identity (it can also be checked by hand) |
| `second_sl8.py` | this family at one point of its moduli for all y, in another basis; independent code | no |
| `neutral_check.py`, `cases_check.py`, `r4_check.py`, `charges_check.py` | the component formulas and case distinctions for rank four and for one U(1), in integers | no |
| `identities_forms.py`, `identities_matrices.py` | the tensor identities of the two-body theorem at random tensors, exactly | no |
| `vacuum_so62.py`, `torus_formulas.py`, `examples.py` | a known vacuum in integers, the formulas for rank four for random data, the numbers of the section on complements | no |

How to run them is described in `programs/README.txt`. The workflow *Checks* runs the short programs, the workflow *Interval computations* runs both long programs in 16 jobs, about five core hours together. The complete run of 23 December 2026 certified all parts of both programs, with 19 876 525 and 20 577 758 boxes (three-charge case included). These programs are unchanged.

## Version history
- **3.1.2 (24 December 2026).** Pointer to [quantavane-n8-flat-vacua](https://github.com/arhancanli/quantavane-n8-flat-vacua). No theorem and no number has changed.
- **3.1 and 3.1.1 (24 December 2026).** Credit corrected (3.1.1 also in Section 1.1): the vacuum with SO(3)×SO(3) symmetry was found by G. Dall'Agata and G. Inverso (arXiv:1211.3414). No theorem and no number has changed.
- **3.0 (24 December 2026).** Vacua with all supersymmetry broken whose largest invariant torus has rank three (Theorem 12, Sections 9 to 13): the complete list, and the sign. The work of Trott and the vacuum M5 of Dall'Agata, Inverso and Partipilo are credited. The numbers of the theorems and sections up to Section 8 are those of version 2.1.
- **2.1 (24 December 2026).** Micchelli's theorem of 1986 is credited for the sign at plane vectors, which versions 1.0 and 2.0 presented as our result.
- **2.0 (December 2026).** The neutral vectors in the case of rank four are proved to be massless; one unbroken U(1); the family of Section 7 with the proof of its sign.
- **1.0 (23 December 2026).**

## Status
Not peer reviewed, and nobody outside the project has checked it. The case distinctions for rank three are long; they were checked by one further reading inside the project. The proofs have not been formalized in a proof assistant. AI tools were used for assistance in all parts of this work: finding and writing the proof, the programs, the literature search, the internal checks and the text. The author takes responsibility for the content.

## Licence
Copyright (c) 2026 Arhan Canli (Quantavane). Text: CC BY 4.0 (`LICENSE`). Programs: MIT (`LICENSE-CODE`).
