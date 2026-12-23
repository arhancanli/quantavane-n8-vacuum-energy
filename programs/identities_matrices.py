"""Exact check of the matrix identities behind Theorem 1 (every gauging: the mass-squared operator is at most two-body).
Second program, separate from identities_forms.py: here whole matrices on Lambda^2, Lambda^3, Lambda^4 are compared, entry by entry, modulo the prime
P = 67108859, for random tensors A_2 and "bar A_2" that are independent of each other (antisymmetric and traceless, nothing else is assumed).
The left sides are the printed formulas with their antisymmetrisation brackets written out literally; the right sides are lifts of k-body operators, built
from the signs of splitting n indices into k + (n-k). Equation numbers: (2.x), (A.x) of arXiv:1205.4711. Last line: RESULT ALL CHECKS PASSED or RESULT FAILED."""
import numpy as np, itertools, math, sys, time
t0 = time.time(); P = 67108859; rng = np.random.default_rng(20261223); D = 8; ok = True
sets = {n: list(itertools.combinations(range(D), n)) for n in range(9)}; pos = {n: {s: i for i, s in enumerate(sets[n])} for n in sets}
inv = lambda n: pow(n % P, P - 2, P); q = lambda a, b: a % P * inv(b) % P
def sign(seq): return (-1) ** sum(seq[i] > seq[j] for i in range(len(seq)) for j in range(i + 1, len(seq)))
def mm(*M):
    R = M[0] % P
    for X in M[1:]: R = R @ (X % P) % P
    return R
def tensor():                      # A[i,j,k,l], antisymmetric in jkl, sum_i A[i,i,k,l] = 0
    A = np.zeros((D,) * 4, np.int64)
    for i in range(D):
        for s in sets[3]:
            v = int(rng.integers(1, P))
            for p in itertools.permutations(range(3)): A[(i,) + tuple(s[a] for a in p)] = sign(p) * v % P
    for k, l in sets[2]:
        i = min(set(range(D)) - {k, l}); v = -sum(int(A[j, j, k, l]) for j in range(D) if j != i) % P
        for p in itertools.permutations(range(3)): A[(i,) + tuple((i, k, l)[a] for a in p)] = sign(p) * v % P
    return A
A, Ab = tensor(), tensor(); assert not (np.einsum('iikl->kl', A) % P).any() and not (np.einsum('iikl->kl', Ab) % P).any()
def con(X, Y, k):                  # contract the last k indices of X with the last k of Y: result [x..., y...]
    a, b = X.shape[:X.ndim - k], Y.shape[:Y.ndim - k]; return (X.reshape(-1, D ** k) @ Y.reshape(-1, D ** k).T % P).reshape(a + b)
def ordered(f, n):                 # f(lower index arrays, upper index arrays) with unit-weight antisymmetrisation of n lower and n upper indices, on ordered index sets
    S = np.array(sets[n]).T; R = np.zeros((S.shape[1],) * 2, np.int64)
    for s in itertools.permutations(range(n)):
        for t in itertools.permutations(range(n)): R = (R + sign(s) * sign(t) * f([S[a][:, None] for a in s], [S[a][None, :] for a in t])) % P
    return R * inv(math.factorial(n) ** 2) % P
split = {}
for n in range(1, 5):
    for k in range(0, n + 1):
        M = np.zeros((len(sets[n - k]), len(sets[k]), len(sets[n])), np.int64)
        for i, s in enumerate(sets[n]):
            for K in itertools.combinations(s, k):
                R = tuple(x for x in s if x not in K); M[pos[n - k][R], pos[k][K], i] = sign(K + R)
        split[n, k] = M
def lift(T, k, n): return sum(mm(S.T, T, S) for S in split[n, k]) % P     # T: matrix on ordered k-sets
def one(n): return np.eye(len(sets[n]), dtype=np.int64)
def check(name, X, Y):
    global ok; good = not ((X - Y) % P).any() and (X % P).any(); ok &= good; print('%-88s %s' % (name, 'ok' if good else 'FAILED'))
d = np.eye(D, dtype=np.int64)
Bt = con(A, Ab, 3); C = np.einsum('miab,mkab->ik', Ab.astype(object), A.astype(object)).astype(object) % P
C = C.astype(np.int64); a = int(np.trace(Bt)) % P; assert a == int(np.trace(C)) % P
E = con(A, Ab, 2).transpose(0, 3, 1, 2)             # E[i,j,k,l] = A_i^{k ab} bar A^l_{j ab}
Ft = np.zeros((D,) * 4, np.int64)
for t in range(D):
    for s in range(D): Ft = (Ft + np.multiply.outer(Ab[t, :, :, s], A[t, :, :, s])) % P     # F_ij^kl = bar A^t_{ijs} A_t^{kls}
S2 = np.array(sets[2]).T; o2 = lambda T: T[S2[0][:, None], S2[1][:, None], S2[0][None], S2[1][None]] % P
W = -(o2(E) - o2(E.transpose(1, 0, 2, 3)) - o2(E.transpose(0, 1, 3, 2)) + o2(E.transpose(1, 0, 3, 2))) % P; F = o2(Ft)
S3 = np.array(sets[3]).T; I3 = Ab[:, S3[0], S3[1], S3[2]].T @ A[:, S3[0], S3[1], S3[2]] % P                                     # I_ijk^mnp = bar A^r_ijk A_r^mnp
# Lambda^2, (2.13)
M = ordered(lambda i, k: (-inv(6) * (con(A, Ab, 3)[i[0], k[1]] * d[i[1], k[0]] % P) + inv(2) * E[i[0], i[1], k[0], k[1]]) % P, 2)
check('Lambda^2: 4 (2.13) = [B]/6 - [W]/2', 4 * M, q(1, 6) * lift(Bt, 1, 2) - q(1, 2) * lift(W, 2, 2))
def tmat(X): # t_ab^{klmn} = delta_[a^[k X_b]^{lmn]}, rows a<b, columns ordered klmn
    R = np.zeros((28, 70), np.int64); S = np.array(sets[4]).T
    for p in itertools.permutations(range(4)):
        k = [S[x][None] for x in p]
        for u, v, g in ((0, 1, 1), (1, 0, -1)): R = (R + sign(p) * g * d[S2[u][:, None], k[0]] * X[S2[v][:, None], k[1], k[2], k[3]]) % P
    return R * inv(48) % P
t, tb = tmat(A), tmat(Ab); check('Lambda^2: 4 (2.13) = 64 sum over K of t_ij^K bar t^kl_K (locality and Goldstone norm)', 4 * M, 64 * mm(t, tb.T))
star = np.zeros((70, 70), np.int64)
for i, s in enumerate(sets[4]): r = tuple(x for x in range(D) if x not in s); star[pos[4][r], i] = sign(s + r)
o3 = A[:, np.array(sets[3])[:, 0], np.array(sets[3])[:, 1], np.array(sets[3])[:, 2]]; Nt = np.zeros((D,) * 4, np.int64)   # (2.14) before antisymmetrisation: A_i^{pqr} eps_{j pqr mns k} A_l^{mns} / 36
for x, X in enumerate(sets[3]):
    for y, Y in enumerate(sets[3]):
        r = [z for z in range(D) if z not in X and z not in Y]
        if len(r) == 2:
            for j, k in (r, r[::-1]): Nt[:, j, k, :] = (Nt[:, j, k, :] + sign((j,) + X + Y + (k,)) * np.multiply.outer(o3[:, x], o3[:, y])) % P
N14 = ordered(lambda i, k: Nt[i[0], i[1], k[0], k[1]], 2); R14 = 16 * mm(t, star, t.T); sg = -1 if not ((N14 + R14) % P).any() else 1
check('Lambda^2: (2.14) = %+d * 16 t * t^T (the 56 x 56 matrix is a sum of V V^+)' % sg, N14, sg * R14)
# Lambda^3, (2.19) and (A.4)
def half(X):  # 12 (2.19)/sqrt 2 = eps^{ijkpqr[lm} X^{n]}_{pqr}
    R = np.zeros((56, 56), np.int64)
    for i, I in enumerate(sets[3]):
        for j, J in enumerate(sets[3]):
            v = 0
            for l, m, n in ((0, 1, 2), (1, 2, 0), (2, 0, 1)):
                r = tuple(x for x in range(D) if x not in I and x not in (J[l], J[m]))
                if len(r) == 3 and J[l] not in I and J[m] not in I: v += 6 * sign(I + r + (J[l], J[m])) * int(X[(J[n],) + r])
            R[i, j] = v * inv(3) % P
    return R
up, dn = half(Ab), half(A)          # rows: upper external indices; rows: lower external indices
MM = 36 * q(2, 144) * mm(dn, up.T) % P                               # [lower, upper] ordered basis: (6M)(6M)^+
IIf = np.einsum('mrij,knpr->ijkmnp', Ab.astype(object), A.astype(object)) % P; IIf = IIf.astype(np.int64)
II = 9 * ordered(lambda i, k: IIf[i[0], i[1], i[2], k[0], k[1], k[2]], 3) % P
check('Lambda^3: (6M)(6M)^+ = [B]/3 - [W] + 2 II', MM, q(1, 3) * lift(Bt, 1, 3) - lift(W, 2, 3) + 2 * II)
E3 = E.transpose(1, 0, 3, 2)         # bar A^n_{j rs} A_k^{p rs} as [j,k,n,p]
XA4 = (I3 - II - 9 * ordered(lambda i, k: d[i[0], k[0]] * E3[i[1], i[2], k[1], k[2]], 3) - 9 * ordered(lambda i, k: d[i[0], k[0]] * d[i[1], k[1]] * C[i[2], k[2]], 3) + a * ordered(lambda i, k: d[i[0], k[0]] * d[i[1], k[1]] * d[i[2], k[2]], 3)) % P
check('Lambda^3: (A.4) = [I] - II + [W]/4 - [C]/2 + a/6', XA4, lift(I3, 3, 3) - II + q(1, 4) * lift(W, 2, 3) - q(1, 2) * lift(C, 1, 3) + q(a, 6) * one(3))
# Lambda^4, (2.15) without its term -A_ab A^ab/2, and the Goldstone matrix
first = ordered(lambda i, k: (E[i[0], i[1], k[0], k[1]] - inv(4) * Ft[i[0], i[1], k[0], k[1]]) % P * d[i[2], k[2]] * d[i[3], k[3]], 4)
third = ordered(lambda i, k: A[i[0], k[0], k[1], k[2]] * Ab[k[3], i[1], i[2], i[3]] % P, 4); unit = one(4) * inv(24)
sc = 24 * (6 * first + q(5 * a, 24) * unit - q(2, 3) * third) % P; III = 16 * third % P; g = tb.T @ t % P
check('Lambda^4: 24 (2.15) = -[W]/2 - [F]/2 - III + 5a/24   (term with A_1 left out)', sc, -q(1, 2) * lift(W, 2, 4) - q(1, 2) * lift(F, 2, 4) - III + q(5 * a, 24) * one(4))
check('Lambda^4: 64 g = [I] + III,  g = sum over a<b of bar t^ab t_ab', 64 * g, lift(I3, 3, 4) + III)
J = lambda K: mm(star, K.T, star.T)   # K -> J K J for hermitian K, J = complex conjugation followed by duality
check('conjugation: J[I]J = a/6 - [C]/2 + [F] - [I]', J(lift(I3, 3, 4)), q(a, 6) * one(4) - q(1, 2) * lift(C, 1, 4) + lift(F, 2, 4) - lift(I3, 3, 4))
check('conjugation: J[F]J = a/2 - [C] + [F]', J(lift(F, 2, 4)), q(a, 2) * one(4) - lift(C, 1, 4) + lift(F, 2, 4))
check('conjugation: J[W]J = a - [B+C] + [W]', J(lift(W, 2, 4)), a * one(4) - lift((Bt + C) % P, 1, 4) + lift(W, 2, 4))
sym = lambda K: inv(2) * ((K + J(K)) % P) % P
check('Lambda^4: symmetrised (2.15) + Goldstone matrix = -[W]/2 + [B+C]/4 - a/12', sym(sc) + 32 * ((g + J(g)) % P), -q(1, 2) * lift(W, 2, 4) + q(1, 4) * lift((Bt + C) % P, 1, 4) - q(a, 12) * one(4))
# contraction of (A.1): bar and unbar A_1 independent symmetric matrices
a1 = rng.integers(1, P, (D, D)); a1 = (a1 + a1.T) % P; b1 = rng.integers(1, P, (D, D)); b1 = (b1 + b1.T) % P; h2 = a1 @ b1 % P   # h2_i^j = A_ip A^jp
ob = lambda X: X.astype(object)
Y = np.einsum('kipq,kjpq->ij', ob(Ab), ob(A)) - np.einsum('ikpq,jkpq->ij', ob(A), ob(Ab)) - 2 * np.einsum('kikp,jp->ij', ob(Ab), ob(b1)) - 2 * np.einsum('jikp,kp->ij', ob(Ab), ob(b1)) - 2 * np.einsum('kjkp,ip->ij', ob(A), ob(a1)) - 2 * np.einsum('ijkp,kp->ij', ob(A), ob(a1)) - 2 * ob(d) * int(np.trace(h2)) + 16 * ob(h2)
check('contraction of (A.1) = C - B - 2 A_ab A^ab + 16 A_1 bar A_1', (Y % P).astype(np.int64), C - Bt - 2 * int(np.trace(h2)) * d + 16 * h2)
print('time %.1f s' % (time.time() - t0)); print('RESULT ALL CHECKS PASSED' if ok else 'RESULT FAILED'); sys.exit(0 if ok else 1)
