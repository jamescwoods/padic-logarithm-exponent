# Existence of the dimension m for the companion script's parameter set, with the extra v2 requirements:
#   real place (c_inf = log2/4, R = 100 K l_r), label ratio 2(m+1)(CA)^m < eta/2, and all v0-, w0-error terms.
from fractions import Fraction as Fr
from mpmath import mp, mpf, log, exp
mp.dps = 60
nu, omega, delta = Fr(201, 100), Fr(501, 1000), Fr(1, 1000)
theta, A = 1 - delta, 1 - omega * delta
eta, C, B, F = Fr(1, 10**7), Fr(2001, 2000), Fr(3997997, 4000000), 10**12
g = nu * (A * (1 - eta) - theta) - (1 - theta)
assert Fr(1, 2) < omega < 1 - 1 / nu and A**2 < theta < A and nu * (A - theta) > 1 - theta
assert A / theta < C < 1 / A and A < B < min(1 / C, C * theta) and g > 0 and F > 2 / theta and nu / F < min(g, 1) / 10
assert C * A < 1 < B / A and C * B < 1 and C * theta > B
f = lambda x: mpf(x.numerator) / mpf(x.denominator)
N = f(nu)                                   # total rate (any split among the places)
a = 7; L = 18                                # even, divisible by exponents of (Z/8)^x and (Z/27)^x
assert pow(a, L, 8) == 1 and pow(a, L, 27) == 1
r1, r2 = a**L, 1; lr = 1 + max(r1, r2); R0 = max(r1, r2)
cs = {'inf': log(2) / 4, 2: log(mpf(3) / 2) / 2, 3: log(mpf(9) / 2) / 2}
Lam = 4 * log(2)
def cond(m):
    logK = m * log(f(C)); logw0 = -m * log(f(B))
    logv0 = log(2) + logK + log(1 - exp(-logK)) + m * (log(f(theta)) - log(f(B)))       # lower bound for v0
    J = f(eta)**2 * exp(m * (log(f(B)) - log(f(A)))) / (2 * (m + 1))
    first = min(cs.values()) * J
    ratio = 2 * (m + 1) * exp(m * log(f(C * A)))
    inv_v0 = exp(-logv0); K_over_w0 = exp(logK - logw0); inv_w0 = exp(-logw0)
    real_active = (Lam * F * m + 2 * log(2)) * inv_v0 + 100 * lr * K_over_w0 + log(r2 if r2 > 1 else 1) * K_over_w0
    real_other = (Lam * F * m + log(2)) * inv_v0 + log(mpf(R0)) * K_over_w0 + log(2) * inv_w0
    padic = (4 * log(2) + 4 * log(3)) * inv_v0
    err = max(real_active, real_other) + padic
    budget = f(g) / 2 - N / F - f(g) / 10
    return first > N + 1 and ratio < f(eta) / 2 and err < budget, (first, ratio, err, budget, logK / log(10))
m = 1
while not cond(m)[0]: m *= 2
lo, hi = m // 2, m
while hi - lo > 1:
    mid = (lo + hi) // 2
    if cond(mid)[0]: hi = mid
    else: lo = mid
ok, (first, ratio, err, budget, l10K) = cond(hi)
print(f"g = {g} ; m = {hi} works: c_min*J = {float(first):.4g} > N+1 = {float(N+1):.3f}; label ratio = {float(ratio):.3g} < eta/2 = {float(f(eta)/2):.3g};")
print(f"   v0,w0 error terms = {float(err):.3g} < budget {float(budget):.3g};  log10 K = {float(l10K):.0f}")
for mm in (hi, 2 * hi, 10 * hi): assert cond(mm)[0]
