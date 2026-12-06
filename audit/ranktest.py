# Exact (mod a 31-bit prime) rank tests of the interpolation matrix of Section 2/3:
#   rows (j,k,beta): v0 k + <w,beta>/theta < H ;  cols (h,alpha): w0 h + <w,alpha> <= H
#   entry = [t^k U^beta]  y_j^h (1+t)^h prod_i (c_ji + G_i(t) + U_i)^alpha_i
# Full rank mod Q implies full rank over the rationals.
import sys, time, itertools
import numpy as np
from fractions import Fraction as Fr
from math import comb, ceil, floor

Q = 2147483647

def inv(a): return pow(int(a) % Q, Q - 2, Q)
def fmod(x):
    x = Fr(x); return (x.numerator % Q) * inv(x.denominator) % Q

def conv_mod(a, b, n):
    a = a[:n]; b = b[:n]
    al = a & 0xFFFF; ah = a >> 16
    c1 = np.convolve(al, b)[:n] % Q
    c2 = np.convolve(ah, b)[:n] % Q
    return (c1 + (c2 << 16) % Q) % Q

def rank_mod(A):
    A = A % Q
    M, N = A.shape
    r = 0
    for c in range(N):
        if r == M: break
        nz = np.flatnonzero(A[r:, c])
        if nz.size == 0: continue
        p = nz[0] + r
        if p != r: A[[r, p]] = A[[p, r]]
        A[r, c:] = (A[r, c:] * inv(A[r, c])) % Q
        rows = np.flatnonzero(A[r + 1:, c]) + r + 1
        if rows.size:
            A[rows, c:] = (A[rows, c:] - (A[rows, c][:, None] * A[r, c:][None, :]) % Q) % Q
        r += 1
    return r

def build(m, K, theta, w0, v0, w, H, ys, cs, trunc_F=None):
    theta, w0, v0, H = Fr(theta), Fr(w0), Fr(v0), Fr(H)
    w = [Fr(x) for x in w]
    def wt(vec): return sum(w[i] * vec[i] for i in range(m))
    amax = [floor(H / w[i]) for i in range(m)]
    alphas = [a for a in itertools.product(*[range(amax[i] + 1) for i in range(m)]) if wt(a) <= H]
    betas = [b for b in alphas if wt(b) / theta < H]
    kb = {b: ceil((H - wt(b) / theta) / v0) for b in betas}          # k = 0..kb-1  (strict inequality)
    ha = {a: floor((H - wt(a)) / w0) for a in alphas}                # h = 0..ha
    kmax = max(kb.values())
    coloff, off = {}, 0
    for a in alphas: coloff[a] = off; off += ha[a] + 1
    N = off
    rowoff, off = {}, 0
    for j in range(K):
        for b in betas: rowoff[(j, b)] = off; off += kb[b]
    M = off
    A = np.zeros((M, N), dtype=np.int64)
    invn = np.array([0] + [inv(n) for n in range(1, kmax + 1)], dtype=np.int64)
    for j in range(K):
        yj = fmod(ys[j])
        hmax = max(ha.values())
        ypow = np.ones(hmax + 1, dtype=np.int64)
        for h in range(1, hmax + 1): ypow[h] = ypow[h - 1] * yj % Q
        pw = []
        for i in range(m):
            L = np.zeros(kmax, dtype=np.int64)
            T = kmax if trunc_F is None else ceil(Fr(trunc_F) * w[i] / v0)   # G_i = sum_{1<=n<T_i}
            for n in range(1, kmax):
                if n < T: L[n] = invn[n] if n % 2 == 1 else (Q - invn[n]) % Q
            L[0] = fmod(cs[j][i])
            pl = [np.zeros(kmax, dtype=np.int64)]; pl[0][0] = 1
            for a in range(1, amax[i] + 1): pl.append(conv_mod(pl[-1], L, kmax))
            pw.append(pl)
        diffs = sorted({tuple(a[i] - b[i] for i in range(m)) for a in alphas for b in betas if all(b[i] <= a[i] for i in range(m))})
        Tarr = {}
        for d in diffs:
            S = pw[0][d[0]]
            for i in range(1, m): S = conv_mod(S, pw[i][d[i]], kmax)
            hm = ha[d]                                   # largest h-range occurs for beta = 0
            arr = np.zeros((hm + 1, kmax), dtype=np.int64)
            arr[0] = S
            for h in range(1, hm + 1):
                arr[h] = arr[h - 1]; arr[h, 1:] = (arr[h, 1:] + arr[h - 1, :-1]) % Q
            Tarr[d] = arr
        for b in betas:
            r0 = rowoff[(j, b)]; kk = kb[b]
            for a in alphas:
                if any(b[i] > a[i] for i in range(m)): continue
                d = tuple(a[i] - b[i] for i in range(m))
                cb = 1
                for i in range(m): cb = cb * comb(a[i], b[i]) % Q
                hh = ha[a] + 1
                blk = Tarr[d][:hh, :kk].T                              # (k, h)
                blk = (blk * cb) % Q
                blk = (blk * ypow[:hh][None, :]) % Q
                A[r0:r0 + kk, coloff[a]:coloff[a] + hh] = blk
    return A, M, N

def run(name, **kw):
    t0 = time.time()
    A, M, N = build(**kw)
    r = rank_mod(A)
    print(f"{name}: H={kw['H']} rows={M} cols={N} rank={r} corank={M - r} "
          f"{'FULL ROW RANK' if r == M else ('rows>cols' if M > N else 'DEFICIENT')}  [{time.time() - t0:.1f}s]", flush=True)
    return M, N, r

if __name__ == "__main__":
    which = sys.argv[1]
    r9 = Fr(9)
    if which == "harness":
        # (a) trivially triangular regime K w0/v0 <= 1 : must be full rank for any centres
        for H in (24, 48):
            run("triangular K=2 th=1/2 w0=1 v0=2 w1=3 centres j*(-88/25)", m=1, K=2, theta=Fr(1, 2), w0=1, v0=2, w=[3], H=H,
                ys=[r9**j for j in range(2)], cs=[[Fr(-88 * j, 25)] for j in range(2)])
        # (b) predicted obstruction: all w_i < theta K w0, equal additive centres, v0 < K w0
        for H in (60, 120, 240):
            run("obstruction K=2 th=1/4 w0=10 v0=10 w1=3 equal centres", m=1, K=2, theta=Fr(1, 4), w0=10, v0=10, w=[3], H=H,
                ys=[r9**j for j in range(2)], cs=[[Fr(0)] for j in range(2)])
        for H in (60, 120, 240):
            run("same weights, centres j*(-88/25)", m=1, K=2, theta=Fr(1, 4), w0=10, v0=10, w=[3], H=H,
                ys=[r9**j for j in range(2)], cs=[[Fr(-88 * j, 25)] for j in range(2)])
        for H in (60, 120, 240):
            run("K=1 th=3/10 w0=10 v0=6 w1=2 (< theta w0)", m=1, K=1, theta=Fr(3, 10), w0=10, v0=6, w=[2], H=H,
                ys=[Fr(1)], cs=[[Fr(0)]])
    if which == "set1":      # inside LJZ (5),(6): K=2, theta=1/4, w0=v0=1, w1=48 > C_* v0 = 46.2 ; R = 192
        n = int(sys.argv[2]); cen = sys.argv[3]
        cs = {"prop": [[Fr(-88 * j, 25)] for j in range(2)], "equal": [[Fr(0)], [Fr(0)]], "gen": [[Fr(3, 7)], [Fr(-11, 5)]]}[cen]
        tr = None if len(sys.argv) < 5 else Fr(sys.argv[4])
        run(f"set1 n={n} centres={cen} trunc_F={tr}", m=1, K=2, theta=Fr(1, 4), w0=1, v0=1, w=[48], H=192 * n,
            ys=[r9**j for j in range(2)], cs=cs, trunc_F=tr)
    if which == "set2":      # K=3, theta=1/5, w0=1, v0=6/5 (non-integer), w1=60 > 46.2*1.2 ; R = 300
        n = int(sys.argv[2]); cen = sys.argv[3]
        cs = {"prop": [[Fr(-88 * j, 25)] for j in range(3)], "equal": [[Fr(0)]] * 3, "gen": [[Fr(3, 7)], [Fr(-11, 5)], [Fr(2, 9)]]}[cen]
        run(f"set2 n={n} centres={cen}", m=1, K=3, theta=Fr(1, 5), w0=1, v0=Fr(6, 5), w=[60], H=300 * n,
            ys=[r9**j for j in range(3)], cs=cs)
    if which == "set3":      # K=1, theta=3/10, w0=1, v0=3/5, w1=30 > 46.2*0.6 ; R = 300
        n = int(sys.argv[2])
        run(f"set3 n={n}", m=1, K=1, theta=Fr(3, 10), w0=1, v0=Fr(3, 5), w=[30], H=300 * n, ys=[Fr(1)], cs=[[Fr(0)]])
    if which == "m2":        # exploratory, far below the stated thresholds
        H = int(sys.argv[2]); w1 = int(sys.argv[3]); w2 = int(sys.argv[4]); cen = sys.argv[5]
        cs = {"same": [[Fr(-88 * j, 25), Fr(-88 * j, 25)] for j in range(2)],
              "diff": [[Fr(-88 * j, 25), Fr(5816 * j, 1699)] for j in range(2)],
              "equal": [[Fr(0), Fr(0)]] * 2}[cen]
        run(f"m=2 K=2 th=1/2 w0=1 v0=1 w=({w1},{w2}) centres={cen}", m=2, K=2, theta=Fr(1, 2), w0=1, v0=1, w=[w1, w2], H=H,
            ys=[r9**j for j in range(2)], cs=cs)
