Programs for "The sign of the one-loop vacuum energy in gauged maximal supergravity" (Arhan Canli, Quantavane), version 1.0
https://github.com/arhancanli/quantavane-n8-vacuum-energy

SHORT PROGRAMS. Python 3.9 or newer with numpy. A few seconds each. The last line is RESULT ALL CHECKS PASSED or RESULT FAILED; exit code 1 on failure.
./run_and_check.sh COMMAND runs a program and fails unless this line is in the output and no check failed.
  python3 identities_matrices.py   identities for (2.13), (2.14), (2.15), (2.19), (A.1), (A.4) of arXiv:1205.4711, whole matrices modulo a prime
  python3 identities_forms.py      the same identities in integers, for random forms, with other code
  python3 vacuum_so62.py           a vacuum of the SO(6,2) gauging: constraints and all 256 eigenvalues, in integers
  python3 torus_formulas.py        formulas for vacua with a torus of rank four, random complex data (floating point)
  python3 examples.py              Str M^8, the SO(3)xSO(3) vacuum, the example with positive energy, and the constants of the proof by hand

LONG PROGRAMS. They prove h > 0 on the compact set of the paper (case IV), the bound for three charges, and the two-variable lemma.
  first.cpp    needs only a C++17 compiler
  second.cpp   needs also FLINT 3 (Ubuntu 24.04: package libflint-dev)
  python3 run_job.py first 0 1 && python3 run_job.py second 0 1 && python3 combine.py .
The main computation has 960 parts for each program; run_job.py PROGRAM JOB JOBS runs a share of them. The last line of combine.py is
RESULT ALL PARTS OF BOTH PROGRAMS CERTIFIED only if every part of both programs is certified with the source files in this folder, every start box
was finished, and both controls failed as they must. If a run was stopped, the missing jobs can be repeated and the files put together.
  check_points.py first|second   compares bounds of the program, for every form, with values of h from the plain sum with 50 digits (called by run_job.py)
What first.cpp assumes about rounding is stated in its first lines. In second.cpp every exponential, sine and cosine that is used for an accepted
box comes from Arb.
