Programs for "The sign of the one-loop vacuum energy in gauged maximal supergravity, and a family of flat vacua" (Arhan Canli, Quantavane), version 3.0
https://github.com/arhancanli/quantavane-n8-vacuum-energy

SHORT PROGRAMS. Python 3.9 or newer with numpy; second_sl8.py needs scipy too. A few seconds each. The last line is RESULT ALL CHECKS PASSED or RESULT FAILED; exit code 1 on failure.
./run_and_check.sh COMMAND runs a program and fails unless this line is in the output and no check failed.
  python3 identities_matrices.py   identities for (2.13), (2.14), (2.15), (2.19), (A.1), (A.4) of arXiv:1205.4711, whole matrices modulo a prime
  python3 identities_forms.py      the same identities in integers, for random forms, with other code
  python3 vacuum_so62.py           a vacuum of the SO(6,2) gauging: constraints and all 256 eigenvalues, in integers
  python3 torus_formulas.py        formulas for vacua with a torus of rank four, random complex data (floating point)
  python3 examples.py              Str M^8, the SO(3)xSO(3) vacuum, the example with positive energy, and the constants of the proof by hand
  python3 neutral_check.py         torus of rank four: component formulas behind the proof that the neutral vectors are massless, in integers
  python3 cases_check.py           the parametrizations of the two graphs in that proof, in integers
  python3 r4_check.py              one unbroken U(1) with a relation 2 w1 = w2 + w3: the changes in the component formulas, in integers
  python3 charges_check.py         the list of invariant components for all integer charges up to 14
  python3 rank_three.py            tori of rank three: the types of charges, the equations of Sections 10 to 12 (modulo a prime, at random points), the family of Section 13 (exact, all parameters).
                                   rank_three.py relations, rank_three.py equations, rank_three.py families run one part. About a minute
  python3 exact1.py                the family of vacua: constraints, V = 0, dV = 0 for all parameters (polynomial identities, exact)
  python3 exact2.py                its masses, 56-dimensional formalism (exact). exact2.py SPIN [y0] runs one spin: 3/2, 1, 1/2 or 0
  python3 exact3.py                the equations B = 9h, C = h + tau, (X), (S) and the masses once more, with the two-body operator of the paper (exact)
  python3 oneloop.py               the identity behind V1 < 0 on the family, supertraces, comparison with arXiv:2101.04149, values of V1
  python3 second_sl8.py            independent program for the family in the real SL(8) basis (exact in y; the gauge algebra in floating point)
e7lib.py and polyfam.py are the libraries of exact1.py, exact2.py, exact3.py, oneloop.py and rank_three.py; polyfam.py contains the shifts and the table of masses.

LONG PROGRAMS. They prove h > 0 on the compact set of the paper (case IV), the bound for three charges, and the two-variable lemma.
  first.cpp    needs only a C++17 compiler
  second.cpp   needs also FLINT 3 (Ubuntu 24.04: package libflint-dev)
  python3 run_job.py first 0 1 && python3 run_job.py second 0 1 && python3 combine.py .
The main computation has 960 parts for each program; run_job.py PROGRAM JOB JOBS runs a share of them. The last line of combine.py is
RESULT ALL PARTS OF BOTH PROGRAMS CERTIFIED only if every part of both programs is certified with the source files in this folder, every start box
was finished, and both controls failed as they must. If a run was stopped, the missing jobs can be repeated and the files put together.
  check_points.py first|second   compares bounds of the program, for every form, with values of h from the plain sum with 50 digits (called by run_job.py)
What first.cpp assumes about rounding is stated at the top of the file. In second.cpp every exponential, sine and cosine that is used for an accepted
box comes from Arb.
