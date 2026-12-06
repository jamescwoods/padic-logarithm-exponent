# End-to-end toy test of Sections 3-5 at p = 2 (edge case), m = 1, exact arithmetic.
#  (I1) entries (3) are integers and equal D_H * (row factor) * (column factor) * L
#  (I2) |Z| <= M! * (entrywise Cauchy bound), the non-asymptotic form of (4)
#  (I3) v_2(Delta) >= min over label choices of  sum_rho (v_2(c) - 2 l) + sum_lambda C(n_lambda,2),
#       the non-asymptotic form of (5)-(7) with s = 1/4 and R -> 1/2  (must hold for EVERY M x M minor)
#  (I4) bound (6) for every coefficient c_{rho,lambda,l}
import random, itertools, sys
from fractions import Fraction as Fr
from math import comb, ceil, floor, log, lcm, gcd, factorial

p = 2
def vp(x, p=2):
    x = Fr(x)
    if x == 0: return 10**9
    v, a, b = 0, x.numerator, x.denominator
    while a % p == 0: a //= p; v += 1
    while b % p == 0: b //= p; v -= 1
    return v

def padic_log(r, N):                       # log_2(r) mod 2^N as an integer, r = 1 mod 8 rational
    r = Fr(r); x = r - 1
    assert vp(x) >= 3
    tot, n = Fr(0), 1
    while n * vp(x) - n.bit_length() <= N + 8:
        tot += Fr((-1) ** (n - 1), n) * x**n; n += 1
    v = max(0, -vp(tot)); assert v == 0
    return tot.numerator * pow(tot.denominator, -1, 1 << N) % (1 << N)

def gauss_reduce(a, b):
    n2 = lambda v: v[0] * v[0] + v[1] * v[1]
    while True:
        if n2(a) < n2(b): a, b = b, a
        t = round(Fr(a[0] * b[0] + a[1] * b[1], n2(b)))
        a = (a[0] - t * b[0], a[1] - t * b[1])
        if n2(a) >= n2(b): return b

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
def ser_pow(a, e, n):
    r = [Fr(1)] + [Fr(0)] * (n - 1)
    for _ in range(e): r = ser_mul(r, a, n)
    return r

def mincost(cost, M, labels):
    """assign each row a label; cost[r][lam] (None = forbidden) + sum_lam C(n_lam,2). successive shortest paths."""
    INF = float('inf')
    assign = [None] * M; cnt = {l: 0 for l in labels}
    # simple exact method: min-cost flow via repeated Bellman-Ford on residual graph
    for r0 in range(M):
        # nodes: rows, labels, sink ; find cheapest augmenting path from r0
        dist = {('r', r0): 0}; prev = {}
        changed = True
        while changed:
            changed = False
            for node, d in list(dist.items()):
                if node[0] == 'r':
                    r = node[1]
                    for l in labels:
                        if cost[r][l] is None or assign[r] == l: continue
                        nd = d + cost[r][l]
                        if nd < dist.get(('l', l), INF) - 1e-12: dist[('l', l)] = nd; prev[('l', l)] = node; changed = True
                else:
                    l = node[1]
                    for r in range(M):
                        if assign[r] == l:
                            nd = d - cost[r][l]
                            if nd < dist.get(('r', r), INF) - 1e-12: dist[('r', r)] = nd; prev[('r', r)] = node; changed = True
        best, bl = INF, None
        for l in labels:
            if ('l', l) in dist and dist[('l', l)] + cnt[l] < best: best, bl = dist[('l', l)] + cnt[l], l
        assert bl is not None
        node = ('l', bl); cnt[bl] += 1
        while node != ('r', r0):
            pr = prev[node]
            if node[0] == 'l': assign[pr[1]] = node[1]
            node = pr
        # recount (assignments along the path moved rows between labels)
        cnt = {l: sum(1 for a in assign if a == l) for l in labels}
    total = sum(cost[r][assign[r]] for r in range(M)) + sum(comb(c, 2) for c in cnt.values())
    return total, cnt

def run(r, K, theta, w0, v0, F, Hmult, nbits, seed):
    random.seed(seed)
    N = 700
    xi = padic_log(r, N)
    u, b = gauss_reduce((xi % (1 << nbits), 1), (1 << nbits, 0))
    if b < 0: u, b = -u, -b
    d = gcd(abs(u), b); u, b = u // d, b // d
    assert b % 2 == 1
    B = max(abs(u), b)
    verr = vp(Fr((b * xi - u) % (1 << N)))
    nu = verr * log(2) / log(B)
    w1 = ceil(log(B)); H = Fr(Hmult * w1)
    r1, r2 = Fr(r).numerator, Fr(r).denominator; R0 = max(r1, r2)
    T = ceil(Fr(F) * w1 / v0)
    assert F > 2 / theta and K * theta * w0 / v0 < 1 and v0 * T >= F * w1 > w1 / theta
    alphas = [a for a in range(floor(H / w1) + 1)]
    betas = [bb for bb in alphas if w1 * bb / theta < H]
    kb = {bb: ceil((H - w1 * bb / theta) / v0) for bb in betas}
    ha = {a: floor((H - w1 * a) / w0) for a in alphas}
    rows = [(j, k, bb) for j in range(K) for bb in betas for k in range(kb[bb])]
    cols = [(h, a) for a in alphas for h in range(ha[a] + 1)]
    M, Nc = len(rows), len(cols)
    kmax = max(kb.values())
    DH = lcm(*range(1, T)) ** floor(H / w1) if T > 1 else 1
    G = [Fr(0)] + [Fr((-1) ** (q - 1), q) if q < T else Fr(0) for q in range(1, kmax)]
    logs = [Fr(0)] + [Fr((-1) ** (q - 1), q) for q in range(1, kmax)]
    tau = [G[q] - logs[q] for q in range(kmax)]
    # ---- matrices L and Z-entries (3)
    powc = {}
    for j in range(K):
        baseL = [Fr(j * u, b)] + G[1:]; baseZ = [Fr(j * u)] + [b * x for x in G[1:]]
        for e in range(len(alphas)):
            powc[('L', j, e)] = ser_pow(baseL, e, kmax); powc[('Z', j, e)] = ser_pow(baseZ, e, kmax)
    binh = {h: [Fr(comb(h, q)) for q in range(kmax)] for h in range(max(ha.values()) + 1)}
    L = [[Fr(0)] * Nc for _ in range(M)]; Z = [[0] * Nc for _ in range(M)]
    worst_ratio = 0
    for ri, (j, k, bb) in enumerate(rows):
        for ci, (h, a) in enumerate(cols):
            if bb > a: continue
            sL = ser_mul(binh[h], powc[('L', j, a - bb)], k + 1)[k]
            sZ = ser_mul(binh[h], powc[('Z', j, a - bb)], k + 1)[k]
            L[ri][ci] = Fr(r) ** (j * h) * comb(a, bb) * sL
            z = DH * r1 ** (j * h) * r2 ** ((K - 1 - j) * h) * comb(a, bb) * sZ           # entry (3)
            assert z.denominator == 1, "entry (3) not an integer"
            assert z == DH * Fr(1, b**bb) * (r2 ** ((K - 1) * h) * b**a) * L[ri][ci]       # row * column factors
            Z[ri][ci] = int(z)
            bound = DH * R0 ** ((K - 1) * h) * 2**a * 2**k * Fr(3, 2) ** h * ((K + 1) * B) ** (a - bb)
            assert abs(z) <= bound
            if z: worst_ratio = max(worst_ratio, log(abs(z)) - log(bound))
    print(f"r={r} xi=log_2 r, approximant u/b={u}/{b}, B={B}, v_2(b xi - u)={verr}, local exponent nu={nu:.3f}")
    print(f"K={K} theta={theta} w0={w0} v0={v0} w1={w1} F={F} T={T} H={H}: M={M} rows, {Nc} columns, D_H=lcm(1..{T-1})^{floor(H/w1)}")
    print(f"(I1) all {M*Nc} entries (3) are integers and match D_H*row*col*L;  entrywise Cauchy bound holds (max log ratio {worst_ratio:.2f})")
    # ---- coefficients c_{rho,lam,l} and their 2-adic valuations
    xiF = Fr(xi)
    lam_all = alphas
    cost = []
    worst6 = None
    s_log = 2 * log(2)                                      # log(1/s), s = 1/4
    for (j, k, bb) in rows:
        e = j * (Fr(u, b) - xiF)
        rowcost = {}
        for lam in lam_all:
            if lam < bb: rowcost[lam] = None; continue
            best = None
            for l in range(k + 1):
                c = Fr(0)
                for gam in range(lam - bb + 1):
                    co = ser_pow(tau, gam, k - l + 1)[k - l]
                    if co == 0: continue
                    assert gam * T <= k - l
                    c += comb(lam - bb, gam) * (e ** (lam - bb - gam) if lam - bb - gam > 0 else 1) * co
                c *= comb(lam, bb)
                if c == 0: continue
                v = vp(c)
                assert v < 600
                # (6): log|c|_p <= -nu<w,lam-beta> + H(nu/F + nu/w_* + log(1/s)/v0)
                lhs = -v * log(2)
                rhs = -nu * w1 * (lam - bb) + float(H) * (nu / float(F) + nu / w1 + s_log / float(v0))
                assert lhs <= rhs + 1e-9, ("bound (6) fails", j, k, bb, lam, l, lhs, rhs)
                worst6 = max(worst6, lhs - rhs) if worst6 is not None else lhs - rhs
                cand = v - 2 * l
                best = cand if best is None else min(best, cand)
            rowcost[lam] = best
        cost.append(rowcost)
    print(f"(I4) bound (6) holds for every nonzero coefficient (closest margin {worst6:.2f} in natural-log units)")
    lb, cnt = mincost(cost, M, lam_all)
    print(f"(I3) proven lower bound for v_2(Delta) from (5)-(7): {lb}   (label multiplicities {cnt})")
    # ---- random minors
    nz, minv = 0, None
    logfact = sum(log(i) for i in range(1, M + 1))
    for trial in range(12):
        S = sorted(random.sample(range(Nc), M)) if trial else None
        if S is None:                                   # greedy: a guaranteed nonzero minor via exact elimination on L
            Lr = [row[:] for row in L]; S = []; rr = 0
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
            assert rr == M, "matrix does not have full row rank"
        Zdet = det_bareiss([[Z[i][c] for c in S] for i in range(M)])
        if Zdet == 0: continue
        nz += 1
        vZ = vp(Zdet); vDelta = vZ - M * vp(DH)        # column factors r2, b and row factors b are 2-adic units
        assert vDelta >= lb, ("p-adic bound violated", vDelta, lb)
        logZ = log(abs(Zdet))
        arch = (logfact + M * log(DH)
                + sum((K - 1) * cols[c][0] * log(R0) + cols[c][1] * log(2) + cols[c][0] * log(1.5) + cols[c][1] * log((K + 1) * B) for c in S)
                + sum(k * log(2) - bb * log((K + 1) * B) for (j, k, bb) in rows))
        assert logZ <= arch
        minv = vDelta if minv is None else min(minv, vDelta)
        if trial == 0:
            print(f"     full row rank: yes (greedy minor nonzero).  log|Z| = {logZ:.1f} <= (I2) bound {arch:.1f};  v_2(Z) = {vZ}, v_2(Delta) = {vDelta} >= {lb}")
    print(f"     {nz} nonzero minors tested (1 greedy + random): every one satisfies (I2) and (I3); smallest v_2(Delta) seen = {minv}")

run(Fr(9, 25), K=2, theta=Fr(3, 4), w0=1, v0=3, F=3, Hmult=5, nbits=22, seed=1)
print()
run(Fr(9), K=3, theta=Fr(2, 3), w0=1, v0=4, F=Fr(7, 2), Hmult=4, nbits=14, seed=2)
