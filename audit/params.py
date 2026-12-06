# Audit check 2 / 6(a): explicit rational parameters for nu = 2.01 (p = 2) and for S = {2,3}.
from fractions import Fraction as Fr
from mpmath import mp, mpf, log, floor, exp
mp.dps = 60

def choose(nu):
    half = Fr(1, 2)
    omega = Fr(501, 1000)
    assert half < omega < 1 - 1 / nu, "omega window"
    delta = Fr(1, 250)
    theta = 1 - delta
    A = 1 - omega * delta
    assert A * A < theta < A, "A^2 < theta < A"
    assert nu * (A - theta) > 1 - theta, "nu(A-theta) > 1-theta"
    eta = Fr(1, 10**6)
    g = nu * (A * (1 - eta) - theta) - (1 - theta)
    assert g > 0 and 0 < eta < 1
    e = min(g, Fr(1)) / 10
    lo, hi = A / theta, 1 / A
    C = Fr(1002006, 10**6)
    assert lo < C < hi and C > 1, "C window"
    B = Fr(997997, 10**6)
    assert A < B < min(1 / C, C * theta), "B window"
    F = int(max(Fr(2) / theta, nu / e)) + 1
    assert F > 2 / theta and nu / F < e
    # consequences used in Section 2
    assert C * B < 1 and C * theta / B > 1 and B / A > 1 and C * theta < 1
    return dict(nu=nu, omega=omega, delta=delta, theta=theta, A=A, eta=eta, g=g, e=e, C=C, B=B, F=F)

def fl(x): return mpf(x.numerator) / mpf(x.denominator)

def terms(P, m, R0, cs, nus):
    """return (first-branch quantities, v0/w0 error terms) with K in (C^m - 1, C^m]."""
    C, B, th, A, eta, F = (fl(P[k]) if k != 'F' else mpf(P[k]) for k in ('C', 'B', 'theta', 'A', 'eta', 'F'))
    logCm = m * log(C)
    # K = floor(C^m): use lower bound K >= C^m - 1 for v0, upper bound K <= C^m for (K-1) log R0
    logw0 = -m * log(B)
    # v0 = 2 K theta^m w0 >= 2 (C^m - 1) (theta/B)^m
    logv0_lo = log(2) + logCm + log(1 - exp(-logCm)) + m * (log(th) - log(B))
    Lam = 4 * log(2)
    t1 = exp(log(Lam * F * m + log(2)) - logv0_lo)
    t2 = exp(logCm + log(log(mpf(R0))) - logw0) + exp(log(log(mpf(3) / 2)) - logw0)   # ((K-1)logR0 + log 3/2)/w0
    t3 = sum(2 * log(1 / s) for (s, R) in cs) * exp(-logv0_lo)                        # sum_p 2 log(1/s_p)/v0
    lim9 = exp(m * (log(B) - log(A))) / (2 * (m + 1))                                 # limit (9)
    first = [(mpf(1) / 2) * log(R / s) * eta**2 * lim9 for (s, R) in cs]
    return first, t1, t2, t3, logCm

def find_m(P, R0, cs, need_first, budget):
    m = 1
    while True:
        first, t1, t2, t3, _ = terms(P, m, R0, cs, None)
        if min(first) > need_first and t1 + t2 + t3 < budget:
            hi = m; break
        m *= 2
    lo = hi // 2
    while hi - lo > 1:      # bisect (conditions are eventually monotone; report a valid m, not the least)
        mid = (lo + hi) // 2
        first, t1, t2, t3, _ = terms(P, mid, R0, cs, None)
        if min(first) > need_first and t1 + t2 + t3 < budget: hi = mid
        else: lo = mid
    return hi

print("== single prime p = 2, nu = 2.01, a = 3, r = 9 ==")
nu = Fr(201, 100)
P = choose(nu)
for k, v in P.items(): print(f"  {k:6s} = {v}  ~ {float(v):.12g}")
s2, R2 = mpf(1) / 4, mpf(3) / 8
assert mpf(1)/8 < s2 < R2 < mpf(1)/2
m = find_m(P, 9, [(s2, R2)], 3, fl(P['e']))
first, t1, t2, t3, logCm = terms(P, m, 9, [(s2, R2)], None)
print(f"  m = {m}")
print(f"  c eta^2 lim(9) = {float(first[0]):.6g}  (needs > 3)")
print(f"  v0,w0 error terms = {float(t1+t2+t3):.6g}  (needs < e = {float(P['e']):.6g})")
print(f"  log10 K ~ {float(logCm/log(10)):.6g},  K/w0 = (CB)^m ~ 10^{float(m*log(fl(P['C']*P['B']))/log(10)):.5g}")
# then w_* : (1 + log(2K+2) + nu)/w_* < e
wstar = (1 + logCm + log(2) + 1e-9 + fl(nu)) / fl(P['e'])
print(f"  w_* needed > {float(wstar):.6g}; total error then < 3e = {float(3*P['e']):.6g} < g = {float(P['g']):.6g}")
assert first[0] > 3 and t1 + t2 + t3 < fl(P['e']) and 3 * P['e'] < P['g']

print("== S = {2,3}, N = 2.01 = 1.2 + 0.81, a = 5, r = 5^18 ==")
nus = {2: Fr(12, 10), 3: Fr(81, 100)}
N = sum(nus.values()); assert N == nu
assert pow(5, 18, 8) == 1 and pow(5, 18, 27) == 1
s3, R3 = mpf(1) / 9, mpf(1) / 2
assert R3 < mpf(3) ** (-mpf(1) / 2)
need = float(max(nus.values()) + 1)
# budget: E_inf + sum E_p < g/2 ; the F-terms total N/F < e = g/10, leave g/10 for 1/w_* terms
budget = fl(P['g']) / 2 - fl(N) / P['F'] - fl(P['g']) / 10
m2 = find_m(P, 5**18, [(s2, R2), (s3, R3)], need, budget)
first, t1, t2, t3, logCm = terms(P, m2, 5**18, [(s2, R2), (s3, R3)], None)
print(f"  m = {m2}")
print(f"  c_p eta^2 lim(9): p=2 {float(first[0]):.6g}, p=3 {float(first[1]):.6g}  (need > max nu_p + 1 = {need})")
print(f"  N/F = {float(fl(N)/P['F']):.6g}, v0,w0 terms = {float(t1+t2+t3):.6g}, g/2 = {float(P['g']/2):.6g}")
assert min(first) > need and fl(N) / P['F'] + t1 + t2 + t3 + fl(P['g']) / 10 < fl(P['g']) / 2
print("all parameter inequalities hold")
