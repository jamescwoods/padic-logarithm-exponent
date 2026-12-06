# Direct numerical test of inequality (7) (p-adic Schwarz lemma for the test-row determinant D),
# in the limiting form R -> p^{-1/(p-1)}, s = p^-2:
#     v_p(D) >= -2 * sum_rho l_rho + (2 - 1/(p-1)) * sum_lambda C(n_lambda, 2)
# for arbitrary test rows (j, lambda, l) and arbitrary columns P = Y^h X^alpha. m = 1 and m = 2, p = 2, 3, 5.
import random, itertools
from fractions import Fraction as Fr
from math import comb, lcm, prod

def vp(x, p):
    x = Fr(x)
    if x == 0: return None
    v, a, b = 0, x.numerator, x.denominator
    while a % p == 0: a //= p; v += 1
    while b % p == 0: b //= p; v -= 1
    return v

def padic_log(r, p, N):
    x = Fr(r) - 1; vx = vp(x, p); assert vx >= 3
    tot, n = Fr(0), 1
    while n * vx - 2 * len(str(n)) * 4 <= N + 8:
        tot += Fr((-1) ** (n - 1), n) * x**n; n += 1
    assert vp(tot, p) >= 0
    return tot.numerator * pow(tot.denominator, -1, p**N) % p**N

def det_bareiss(A):
    A = [row[:] for row in A]; n = len(A); sign = 1; prev = 1
    for i in range(n - 1):
        if A[i][i] == 0:
            for r in range(i + 1, n):
                if A[r][i] != 0: A[i], A[r] = A[r], A[i]; sign = -sign; break
            else: return 0
        for r in range(i + 1, n):
            for c in range(i + 1, n):
                A[r][c] = (A[r][c] * A[i][i] - A[r][i] * A[i][c]) // prev
        prev = A[i][i]
    return sign * A[-1][-1]

def ser_mul(a, b, n):
    c = [Fr(0)] * n
    for i, x in enumerate(a):
        if x == 0: continue
        for j in range(n - i):
            if b[j] != 0: c[i + j] += x * b[j]
    return c

def trial(p, r, m, K, M, lmax, amax, hmax, mode, N, rng):
    xi = Fr(padic_log(r, p, N))
    n = lmax + 1
    logs = [Fr(0)] + [Fr((-1) ** (q - 1), q) for q in range(1, n)]
    lab_space = list(itertools.product(range(amax + 1), repeat=m))
    # test rows (j, lambda, l), pairwise distinct
    rows = set()
    while len(rows) < M:
        lam = lab_space[0] if mode == "one-label" else rng.choice(lab_space[:max(1, len(lab_space) // (3 if mode == "few" else 1))])
        rows.add((rng.randrange(K), lam, rng.randrange(lmax + 1)))
    rows = sorted(rows)
    cols_all = [(h, a) for h in range(hmax + 1) for a in itertools.product(range(amax + 2), repeat=m)]
    zpow = {}
    def zjpow(j, e):
        if (j, e) not in zpow:
            base = [j * xi] + logs[1:]
            s = [Fr(1)] + [Fr(0)] * (n - 1)
            for _ in range(e): s = ser_mul(s, base, n)
            zpow[(j, e)] = s
        return zpow[(j, e)]
    for attempt in range(20):
        cols = rng.sample(cols_all, M)
        A = []
        scale_v = 0
        for (j, lam, l) in rows:
            row = []
            for (h, a) in cols:
                if any(lam[i] > a[i] for i in range(m)): row.append(Fr(0)); continue
                e = sum(a[i] - lam[i] for i in range(m))
                s = ser_mul([Fr(comb(h, q)) for q in range(n)], zjpow(j, e), l + 1)[l]
                row.append(prod(comb(a[i], lam[i]) for i in range(m)) * Fr(r) ** (j * h) * s)
            d = lcm(*[x.denominator for x in row])
            scale_v += vp(d, p)
            A.append([int(x * d) for x in row])
        det = det_bareiss(A)
        if det != 0: break
    else:
        return None
    v = vp(det, p) - scale_v
    assert v < N - 200, "precision"
    cnt = {}
    for (_, lam, _) in rows: cnt[lam] = cnt.get(lam, 0) + 1
    bound = -2 * sum(l for (_, _, l) in rows) + Fr(2 * (p - 1) - 1, p - 1) * sum(comb(c, 2) for c in cnt.values())
    return v, bound, max(cnt.values())

rng = random.Random(11)
for (p, r) in ((2, Fr(9, 25)), (2, Fr(9)), (3, Fr(28)), (3, Fr(55, 82)), (5, Fr(126))):
    for m in (1, 2):
        worst = None; done = 0
        for mode in ("one-label", "few", "any"):
            for rep in range(3):
                res = trial(p, r, m, K=4, M=14 if m == 1 else 12, lmax=4, amax=3 if m == 1 else 2, hmax=6, mode=mode, N=1500, rng=rng)
                if res is None: continue
                v, b, mult = res
                assert v >= b, ("(7) violated", p, r, m, mode, v, b)
                done += 1
                worst = (v - b) if worst is None else min(worst, v - b)
        print(f"p={p} r={r} m={m}: (7) holds in {done} nonzero determinants; smallest slack v_p(D) - bound = {float(worst):.1f}")
