# Audit check 4 / 6(d): identity (5) verified exactly on toy instances, m = 1 and m = 2.
# xi is kept as a formal symbol: the only analytic input in (5) is exp(h z_j(t)) = r^{jh} (1+t)^h,
# so with that substitution (5) must hold identically in xi (all positive powers of xi cancel).
import itertools, random
from fractions import Fraction as Fr
from math import comb
import sympy as sp

xi = sp.Symbol('xi')

def ser_mul(a, b, n):
    c = [sp.Integer(0)] * n
    for i, x in enumerate(a):
        if x == 0: continue
        for j, y in enumerate(b):
            if i + j >= n: break
            c[i + j] += x * y
    return [sp.expand(x) for x in c]

def ser_pow(a, e, n):
    r = [sp.Integer(1)] + [sp.Integer(0)] * (n - 1)
    for _ in range(e): r = ser_mul(r, a, n)
    return r

def check(m, K, r, us, bs, Ts, j, k, beta, h, alpha):
    n = k + 1
    logs = [sp.Integer(0)] + [sp.Rational((-1) ** (q - 1), q) for q in range(1, n)]          # log(1+t)
    G = [[sp.Integer(0)] + [sp.Rational((-1) ** (q - 1), q) if q < Ts[i] else sp.Integer(0) for q in range(1, n)] for i in range(m)]
    tau = [[G[i][q] - logs[q] for q in range(n)] for i in range(m)]
    one_t_h = [sp.Integer(comb(h, q)) for q in range(n)]
    # LHS
    if any(beta[i] > alpha[i] for i in range(m)):
        lhs = sp.Integer(0)
    else:
        s = one_t_h
        for i in range(m):
            base = [sp.Rational(j * us[i], bs[i]) + G[i][0]] + G[i][1:]
            s = ser_mul(s, ser_pow(base, alpha[i] - beta[i], n), n)
        lhs = sp.Rational(r) ** (j * h) * sp.prod([comb(alpha[i], beta[i]) for i in range(m)]) * s[k]
    # RHS
    zj = [j * xi + logs[0]] + logs[1:]
    e = [j * (sp.Rational(us[i], bs[i]) - xi) for i in range(m)]
    rhs = sp.Integer(0)
    for lam in itertools.product(*[range(beta[i], alpha[i] + 1) for i in range(m)]):
        f = ser_mul(one_t_h, ser_pow(zj, sum(alpha[i] - lam[i] for i in range(m)), n), n)
        f = [sp.Rational(r) ** (j * h) * sp.prod([comb(alpha[i], lam[i]) for i in range(m)]) * x for x in f]
        for ell in range(0, k + 1):
            c = sp.Integer(0)
            for gam in itertools.product(*[range(0, lam[i] - beta[i] + 1) for i in range(m)]):
                tg = [sp.Integer(1)] + [sp.Integer(0)] * (n - 1)
                for i in range(m): tg = ser_mul(tg, ser_pow(tau[i], gam[i], n), n)
                coef = tg[k - ell]
                if coef == 0: continue
                # structural claim used for (6): nonzero only if sum gamma_i T_i <= k - ell
                assert sum(gam[i] * Ts[i] for i in range(m)) <= k - ell
                c += sp.prod([comb(lam[i] - beta[i], gam[i]) * e[i] ** (lam[i] - beta[i] - gam[i]) for i in range(m)]) * coef
            c *= sp.prod([comb(lam[i], beta[i]) for i in range(m)])
            rhs += c * f[ell]
    diff = sp.expand(lhs - rhs)
    return diff == 0, sp.degree(sp.expand(rhs), xi) if sp.expand(rhs) != 0 else 0

random.seed(7)
cnt = 0
for m in (1, 2):
    for trial in range(40 if m == 1 else 30):
        K = 3
        r = sp.Rational(random.choice([9, 25, 49, 81]), random.choice([1, 17, 5 * 5]))
        us = [random.randint(-60, 60) for _ in range(m)]
        bs = [random.choice([1, 3, 5, 7, 25, 27]) for _ in range(m)]
        Ts = [random.randint(1, 4) for _ in range(m)]
        j = random.randint(0, K - 1)
        k = random.randint(0, 6)
        alpha = [random.randint(0, 3) for _ in range(m)]
        beta = [random.randint(0, alpha[i]) for i in range(m)]
        h = random.randint(0, 5)
        ok, deg = check(m, K, r, us, bs, Ts, j, k, beta, h, alpha)
        assert ok, (m, r, us, bs, Ts, j, k, beta, h, alpha)
        cnt += 1
    print(f"m = {m}: identity (5) holds identically in xi on all random instances")
print("instances checked:", cnt)
