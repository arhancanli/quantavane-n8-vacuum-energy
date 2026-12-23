"""Exact checks of the numbers in the section on complements, and of small constants in the proof by hand. Last line: RESULT ALL CHECKS PASSED or RESULT FAILED."""
import itertools, math, random, sys
from fractions import Fraction as Q
ok = []; random.seed(5)
def check(name, good): ok.append(bool(good)); print('%-100s %s' % (name, 'ok' if good else 'FAILED'))
N = list(itertools.product((-1, 0, 1), repeat=4)); c = {n: math.prod(2 if x == 0 else -1 for x in n) for n in N}       # signed number of states with charge n
def m2(G, n): return sum(G[i][j] * n[i] * n[j] for i in range(4) for j in range(4))
def strace(G, k): return sum(c[n] * m2(G, n) ** k for n in N)
def pairings(G, L=(0, 0, 1, 1, 2, 2, 3, 3)): return 1 if not L else sum(G[L[0]][L[k]] * pairings(G, L[1:k] + L[k + 1:]) for k in range(1, len(L)))
def sym(d, o): G = [[0] * 4 for _ in range(4)]; [G[i].__setitem__(i, d[i]) for i in range(4)]; [(G[i].__setitem__(j, o[i, j]), G[j].__setitem__(i, o[i, j])) for i, j in o]; return G
# 1. Str M^2k for a random rational Gram matrix, and Str M^8 = 384 * (sum over 105 pairings)
G = sym([random.randint(-9, 9) for _ in range(4)], {(i, j): random.randint(-9, 9) for i in range(4) for j in range(i + 1, 4)})
check('random integer Gram matrix: Str M^2k = 0 for k = 0..3 and Str M^8 = 384 x pairings', [strace(G, k) for k in range(4)] == [0] * 4 and strace(G, 4) == 384 * pairings(G) != 0)
# 2. second type: rational points of the circle; formula for Str M^8 and the bound 15/4
def pt(m, n): return Q(m * m - n * n, m * m + n * n), Q(2 * m * n, m * m + n * n)
good = True; least = 99
for _ in range(300):
    (ca, sa), (cb, sb) = pt(random.randint(1, 12), random.randint(1, 12)), pt(random.randint(-12, -1), random.randint(1, 12)); x, y, z = -ca, -cb, ca * cb - sa * sb
    a = [Q(random.randint(1, 9), random.randint(1, 5)) for _ in range(4)]; rho = sym([1] * 4, {(0, 1): x, (2, 3): x, (0, 2): y, (1, 3): y, (0, 3): z, (1, 2): z}); e = x * x + y * y + z * z; p = (x * y) ** 2 + (y * z) ** 2 + (z * x) ** 2
    G = [[a[i] * a[j] * rho[i][j] for j in range(4)] for i in range(4)]; v = -15 + 20 * e + 4 * e * e + 8 * p; good &= 1 - e + 2 * x * y * z == 0 and strace(G, 4) == 384 * math.prod(a) ** 2 * v and 4 * e >= 3 and 4 * v >= 15; least = min(least, float(v))
check('second type: Str M^8 = 384 (a1a2a3a4)^2 (-15+20e+4e^2+8p) >= 1440 (a1a2a3a4)^2, 300 rational points (least factor %.3f)' % least, good)
# 3. vacuum with SO(3)xSO(3): physical states of Table 5 of arXiv:1307.4389, y = exp(-t/6)
H = {0: 2 + 2 * 6 + 11, 3: -4 * 8 - 2 * 24, 6: 3 * 16 + 16, 8: 3 * 6 + 12, 11: -2 * 24, 16: 9}; p = [H.get(k, 0) for k in range(17)]
for _ in range(4): s = list(itertools.accumulate(p)); assert s[-1] == 0; p = s[:-1]
check('SO(3)xSO(3): H = (1-y)^4 P(y), P = ' + str(p), p == [25, 100, 250, 420, 555, 600, 564, 456, 315, 180, 90, 36, 9])
# 4. supertraces and absence of tachyons are not enough: 2G is an integer matrix
G2 = sym([16, 14, 2, 2], {(0, 1): 6, (0, 2): 5, (0, 3): -5, (1, 2): 5, (1, 3): 4, (2, 3): 0}); v = {n: m2(G2, n) for n in N}; assert all(x % 2 == 0 for x in v.values()); v = {n: x // 2 for n, x in v.items()}
check('counterexample: all squared masses are integers >= 0', min(v.values()) >= 0); check('counterexample: Str M^2k for k = 0..4 is 0, 0, 0, 0, 76512', [sum(c[n] * v[n] ** k for n in N) for k in range(5)] == [0, 0, 0, 0, 76512])
up = math.prod(v[n] ** (c[n] * v[n] ** 2) for n in N if c[n] > 0 and v[n] > 0); dn = math.prod(v[n] ** (-c[n] * v[n] ** 2) for n in N if c[n] < 0 and v[n] > 0); f = sum(c[n] * v[n] ** 2 * math.log(v[n]) for n in N if v[n] > 0)
check('counterexample: V1 > 0 by comparison of two integers with %d digits; 64 pi^2 V1 = %.3f' % (up.bit_length() * 0.30103, f), up > dn and 16.86 < f < 16.87)
# 5. constants in the proof by hand (floating point, all with room)
E = math.exp; Lg = math.log
check('case I', 0.5 / (1 - E(-4)) * (1 + E(-7.6)) < 0.5096 and 1.0187 * E(-1.05 ** 2) < 0.34 and 0.5096 * E(-1.6568 ** 2) < 0.0328 and 64 * E(-32 + 4 * 32 ** .5) < 0.006 and 1 - 1.5 * 0.5424 - 0.25 * E(-0.36) - 4 * E(-16) > 0.01 and Lg(0.5096 / 0.382) < 0.291 and 1.25 * 4 - 0.81 * 2 - 0.875 > 2.5)
check('case II', 0.25 * 16.01 ** 2 * (16 * 4.5 ** 4 + 48 * 4.5 ** 2 + 12) * E(-4.5 ** 2) < 8e-4 and 16 / (1 - E(-16)) < 16.01 and min(2 * (s + 4.5) * (4.5 - (2 ** .5 - 1) * s) for s in [k / 100 for k in range(801)]) > 29.6 and 2104 * 312.5 * E(-29.6) < 1e-6 and 1 - 2 / E(1) - E(-2) > 0.1288)
check('case III and the two-variable lemma for b <= 0.48', 8 * E(-29.75) * 4.6 ** 3 / 0.22 ** 3 < 1e-8 and 4 * E(-64) < 1e-5 * (1 - E(-0.25)) ** 3 and 0.48 ** 2 / (1 - E(-0.48 ** 2)) < 1.12 and 1.12 * 2 * E(-1.5) < 0.5 and 1.12 * (2 * 2.12 ** 2 - 1) * E(-2.12 ** 2) + E(-2.6 ** 2) < 0.381)
print('RESULT ALL CHECKS PASSED' if all(ok) else 'RESULT FAILED'); sys.exit(0 if all(ok) else 1)
