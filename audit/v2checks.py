# Delta audit, Sections 9, 11, 12: exact toy checks (formal identities hold for any integers u_i, b_i).
import itertools, random, sys
from fractions import Fraction as Fr
from math import comb, ceil, floor, log, lcm, gcd, factorial, prod
import numpy as np
from scipy.optimize import linear_sum_assignment

def vq(n, q):
    n = abs(int(n)); assert n != 0
    v = 0
    while n % q == 0: n //= q; v += 1
    return v

def ser_mul(a, b, n):
    c = [Fr(0)] * n
    for i, x in enumerate(a[:n]):
        if x == 0: continue
        for j in range(n - i):
            if b[j] != 0: c[i + j] += x * b[j]
    return c
def ser_pow(a, e, n):
    r = [Fr(1)] + [Fr(0)] * (n - 1)
    for _ in range(e): r = ser_mul(r, a, n)
    return r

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

def det_frac(A):
    A = [row[:] for row in A]; n = len(A); d = Fr(1)
    for i in range(n):
        p = next((r for r in range(i, n) if A[r][i] != 0), None)
        if p is None: return Fr(0)
        if p != i: A[i], A[p] = A[p], A[i]; d = -d
        d *= A[i][i]
        for r in range(i + 1, n):
            if A[r][i] != 0:
                f = A[r][i] / A[i][i]
                for c in range(i, n): A[r][c] -= f * A[i][c]
    return d

def build(K, r, us, bs, ws, theta, w0, v0, F, H):
    m = len(us); r = Fr(r); r1, r2 = r.numerator, r.denominator
    H, theta, w0, v0 = Fr(H), Fr(theta), Fr(w0), Fr(v0)
    wt = lambda vec: sum(ws[i] * vec[i] for i in range(m))
    amax = [floor(H / ws[i]) for i in range(m)]
    alphas = [a for a in itertools.product(*[range(x + 1) for x in amax]) if wt(a) <= H]
    betas = [b for b in alphas if wt(b) / theta < H]
    kb = {b: ceil((H - wt(b) / theta) / v0) for b in betas}
    ha = {a: floor((H - wt(a)) / w0) for a in alphas}
    rows = [(j, k, b) for j in range(K) for b in betas for k in range(kb[b])]
    cols = [(h, a) for a in alphas for h in range(ha[a] + 1)]
    T = [ceil(Fr(F) * ws[i] / v0) for i in range(m)]
    assert all(v0 * T[i] >= F * ws[i] > ws[i] / theta for i in range(m))
    kmax = max(kb.values())
    G = [[Fr(0)] + [Fr((-1) ** (n - 1), n) if n < T[i] else Fr(0) for n in range(1, kmax)] for i in range(m)]
    DH = prod(lcm(*range(1, T[i])) ** floor(H / ws[i]) for i in range(m))
    Gpow = [[ser_pow(G[i], e, kmax) for e in range(amax[i] + 1)] for i in range(m)]
    emax = floor(H / w0)
    labels = [(j, e, lam) for j in range(K) for e in range(emax + 1) for lam in alphas]
    le = lambda x, y: all(x[i] <= y[i] for i in range(m))
    binv = lambda x, y: prod(comb(x[i], y[i]) for i in range(m))
    # ---- Z entries (3) and rational L
    Z = [[0] * len(cols) for _ in rows]; L = [[Fr(0)] * len(cols) for _ in rows]
    spow = {}
    def shifted(j, i, e):
        if (j, i, e) not in spow:
            spow[(j, i, e)] = ser_pow([Fr(j * us[i])] + [bs[i] * x for x in G[i][1:]], e, kmax)
        return spow[(j, i, e)]
    for ri, (j, k, bb) in enumerate(rows):
        for ci, (h, a) in enumerate(cols):
            if not le(bb, a): continue
            s = [Fr(comb(h, n)) for n in range(k + 1)]
            for i in range(m): s = ser_mul(s, shifted(j, i, a[i] - bb[i]), k + 1)
            z = DH * r1 ** (j * h) * r2 ** ((K - 1 - j) * h) * binv(a, bb) * s[k]
            assert z.denominator == 1
            Z[ri][ci] = int(z)
            L[ri][ci] = z / (DH * r2 ** ((K - 1) * h) * prod(Fr(bs[i]) ** (a[i] - bb[i]) for i in range(m)))
    # ---- C and V of Section 11
    C = [[0] * len(labels) for _ in rows]; V = [[0] * len(cols) for _ in labels]
    for ri, (j, k, bb) in enumerate(rows):
        for di, (jp, e, lam) in enumerate(labels):
            if jp != j or e > k or not le(bb, lam): continue
            s = [Fr(1)] + [Fr(0)] * (k - e)
            for i in range(m): s = ser_mul(s, Gpow[i][lam[i] - bb[i]], k - e + 1)
            bfac = prod(bs[i] ** (lam[i] - bb[i]) for i in range(m))
            c0 = DH * binv(lam, bb) * s[k - e]
            assert c0.denominator == 1, "C/b^(lam-beta) not integral"
            C[ri][di] = int(c0) * bfac
    for di, (jp, e, lam) in enumerate(labels):
        for ci, (h, a) in enumerate(cols):
            if not le(lam, a) or e > h: continue
            V[di][ci] = r1 ** (jp * h) * r2 ** ((K - 1 - jp) * h) * comb(h, e) * binv(a, lam) * prod((jp * us[i]) ** (a[i] - lam[i]) for i in range(m))
    return dict(m=m, K=K, r1=r1, r2=r2, rows=rows, cols=cols, labels=labels, Z=Z, L=L, C=C, V=V, DH=DH, T=T, H=H, ws=ws,
                w0=w0, v0=v0, theta=theta, F=F, us=us, bs=bs, le=le)

def check_factorization(D):
    Zn = np.array(D['Z'], dtype=object); Cn = np.array(D['C'], dtype=object); Vn = np.array(D['V'], dtype=object)
    P = Cn.dot(Vn)
    assert (P == Zn).all(), "Z != C V"
    return True

def greedy_cols(L, M):
    Lr = [row[:] for row in L]; S = []; rr = 0; Nc = len(L[0])
    for c in range(Nc):
        piv = next((i for i in range(rr, M) if Lr[i][c] != 0), None)
        if piv is None: continue
        Lr[rr], Lr[piv] = Lr[piv], Lr[rr]
        for i in range(rr + 1, M):
            if Lr[i][c] != 0:
                f = Lr[i][c] / Lr[rr][c]
                for cc in range(c, Nc): Lr[i][cc] -= f * Lr[rr][cc]
        S.append(c); rr += 1
        if rr == M: break
    return S if rr == M else None

def matching_bound(D, costfun):
    rows, labels, m, le = D['rows'], D['labels'], D['m'], D['le']
    BIG = 10**9
    cost = np.full((len(rows), len(labels)), BIG, dtype=float)
    for ri, (j, k, bb) in enumerate(rows):
        for di, (jp, e, lam) in enumerate(labels):
            if jp == j and e <= k and le(bb, lam):
                cost[ri, di] = costfun(bb, lam)
    r_ind, c_ind = linear_sum_assignment(cost)
    tot = cost[r_ind, c_ind].sum()
    assert tot < BIG
    return tot

def run(name, q, **kw):
    D = build(**kw)
    rows, cols, labels, m, K = D['rows'], D['cols'], D['labels'], D['m'], D['K']
    M, Nc = len(rows), len(cols)
    print(f"== {name}: m={m} K={K} u={kw['us']} b={kw['bs']} w={kw['ws']} H={kw['H']}: {M} rows, {Nc} cols, {len(labels)} labels, T={D['T']}")
    check_factorization(D)
    print("   Sec.11: Z = C V holds entry by entry; C, V integral; every C entry divisible by b^(lambda-beta)")
    ws, bs, us = D['ws'], D['bs'], D['us']
    Bs = [max(abs(us[i]), bs[i]) for i in range(m)]
    # q-adic bound from distinct labels
    vb = [vq(bs[i], q) if bs[i] % q == 0 else 0 for i in range(m)]
    lbq = matching_bound(D, lambda bb, lam: sum((lam[i] - bb[i]) * vb[i] for i in range(m)))
    # real bound of Section 12 (non-asymptotic form)
    lb_real = matching_bound(D, lambda bb, lam: sum((lam[i] - bb[i]) * log(Bs[i] / bs[i]) for i in range(m)))
    H, w0, v0 = float(D['H']), float(D['w0']), float(D['v0'])
    wstar = min(ws); R0 = max(D['r1'], D['r2'])
    Prow = (floor(D['H'] / D['w0']) + 1) * len({lab[2] for lab in labels})
    S0 = greedy_cols(D['L'], M)
    assert S0 is not None, "no full row rank"
    rnd = random.Random(5); ok = 0; minslack_q = None; minslack_r = None
    for trial in range(8):
        S = S0 if trial == 0 else sorted(rnd.sample(range(Nc), M))
        Zdet = det_bareiss([[D['Z'][i][c] for c in S] for i in range(M)])
        if Zdet == 0: continue
        ok += 1
        # Section 9: d_i >= 0 and the scaling identity
        di = [sum(cols[c][1][i] for c in S) - sum(rw[2][i] for rw in rows) for i in range(m)]
        assert all(x >= 0 for x in di), "d_i < 0 on a nonzero minor"
        if trial < 2:
            Delta = det_frac([[D['L'][i][c] for c in S] for i in range(M)])
            fac = Fr(D['DH']) ** M * Fr(D['r2']) ** ((K - 1) * sum(cols[c][0] for c in S)) * prod(Fr(bs[i]) ** di[i] for i in range(m))
            assert Fr(Zdet) == Delta * fac, "Z/Delta identity fails"
            wbar = sum(sum(ws[i] * rw[2][i] for i in range(m)) for rw in rows) / (M * H)
            lhs = (log(fac.numerator) - log(fac.denominator)) / (M * H)
            Lam = 4 * log(2)
            rhs = 1 - wbar + Lam * float(D['F']) * m / v0 + (K - 1) * log(D['r2']) / w0 if D['r2'] > 1 else 1 - wbar + Lam * float(D['F']) * m / v0
            assert lhs <= rhs + 1e-12, ("scaling bound fails", lhs, rhs)
        # Section 11 q-adic bound
        v = vq(Zdet, q)
        assert v >= lbq - 1e-9, ("q-adic bound violated", v, lbq)
        minslack_q = v - lbq if minslack_q is None else min(minslack_q, v - lbq)
        # Section 12 real bound
        norm = sum(sum(cols[c][1][i] * log(Bs[i]) for i in range(m)) for c in S) - sum(sum(rw[2][i] * log(Bs[i]) for i in range(m)) for rw in rows)
        per_row = log(D['DH']) + (H / wstar) * log(2) + (H / v0) * log(2) + (H / w0) * log(2 * R0 ** (K - 1)) + (H / wstar) * log(2 * K)
        bound = norm + M * log(Prow) + sum(log(i) for i in range(1, M + 1)) + M * per_row - lb_real
        lz = log(abs(Zdet))
        assert lz <= bound + 1e-9, ("real bound of Section 12 violated", lz, bound)
        minslack_r = bound - lz if minslack_r is None else min(minslack_r, bound - lz)
    print(f"   Sec.9: d_i >= 0 and Z/Delta = D_H^M r_2^((K-1) sum h) prod b_i^d_i verified exactly; scaling bound holds")
    print(f"   Sec.11: v_{q}(Z) >= distinct-label bound {lbq:.0f} on all {ok} nonzero minors (smallest slack {minslack_q:.0f})")
    print(f"   Sec.12: log|Z| <= non-asymptotic bound on all {ok} minors (extracted term {lb_real:.1f}, smallest slack {minslack_r:.1f})")

# In the paper's regime v0 < w0 (many more t-orders than Y-degrees), so labels with lambda = beta run out
# and the distinct-label bound is non-trivial.
run("m=1, K=1, v0<w0, denominator 3^4", 3, K=1, r=Fr(9, 25), us=[7], bs=[81], ws=[5], theta=Fr(1, 4), w0=4, v0=2, F=9, H=40)
run("m=1, K=2, v0<w0, large numerator", 3, K=2, r=Fr(9), us=[2003], bs=[3], ws=[8], theta=Fr(1, 5), w0=5, v0=4, F=11, H=80)
run("m=2, K=1, v0<w0, denominators 2*3^2 and 5*3^3", 3, K=1, r=Fr(49, 25), us=[11, -131], bs=[18, 135], ws=[3, 5], theta=Fr(1, 2), w0=4, v0=2, F=5, H=20)
run("m=1, K=3, v0<w0, prime dividing r1 r2, j'=0 rows", 5, K=3, r=Fr(25, 9), us=[-12], bs=[50], ws=[4], theta=Fr(1, 4), w0=4, v0=6, F=9, H=48)
run("m=1, K=2, v0>w0 (trivial matching exists)", 3, K=2, r=Fr(9, 25), us=[7], bs=[81], ws=[5], theta=Fr(3, 4), w0=1, v0=3, F=3, H=25)
