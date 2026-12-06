# Delta audit, Sections 14-15: sharpness constructions, numerator restriction, displayed valuations, label-count limits.
import itertools, random
from fractions import Fraction as Fr
from math import gcd, floor, ceil, log, prod

def vp(x, p):
    x = Fr(x)
    if x == 0: return 10**9
    v, a, b = 0, x.numerator, x.denominator
    while a % p == 0: a //= p; v += 1
    while b % p == 0: b //= p; v -= 1
    return v

def iw_log(a, p, N):
    """Iwasawa log_p of a rational p-unit a, as an integer mod p^N (independent implementation: series for a^L)."""
    a = Fr(a); assert vp(a, p) == 0
    L = 2 if p == 2 else p - 1
    x = a**L - 1
    vx = vp(x, p); assert vx >= (3 if p == 2 else 1)
    Nw = N + 3
    tot, n = Fr(0), 1
    while True:
        # valuation of term n is n*vx - v_p(n) >= n*vx - log_p(n)
        if n * vx - floor(log(n, p) + 1e-9) > Nw and n > 1: break
        tot += Fr((-1) ** (n - 1), n) * x**n; n += 1
    assert vp(tot, p) >= 0
    val = tot.numerator * pow(tot.denominator, -1, p**Nw) % p**Nw      # log(a^L) mod p^Nw
    if p == 2:
        assert val % 2 == 0
        return (val // 2) % p**N
    return val * pow(L, -1, p**Nw) % p**N

def radical(n):
    r, d = 1, 2
    while d * d <= n:
        if n % d == 0:
            r *= d
            while n % d == 0: n //= d
        d += 1
    return r * (n if n > 1 else 1)

N = 90
print("displayed valuations (independent code):")
for (a, p, u, b, want) in ((3, 2, -44, 25, 14), (7, 2, 24, 49, 6), (7, 3, 24, 49, 4)):
    x = iw_log(a, p, N)
    v = vp((b * x - u) % p**N, p)
    assert v == want
    print(f"  v_{p}({b} log_{p} {a} - ({u})) = {v}")
assert 2**6 * 3**4 == 5184 and 49**2 < 5184
print("  24/49: error product 1/5184 at height 49 (exponent %.3f)" % (log(5184) / log(49)))

# d = v_p(log_p a) >= 1 (>= 2 for p = 2) for rational p-units; v_p(u) = d for close reduced approximants
rng = random.Random(3)
for p in (2, 3, 5, 7):
    for _ in range(40):
        while True:
            n, d = rng.randrange(1, 400), rng.randrange(1, 400)
            if n % p and d % p and gcd(n, d) == 1 and n != d: break
        x = iw_log(Fr(n, d), p, 40)
        assert x != 0
        assert vp(x, p) >= (2 if p == 2 else 1)
print("d = v_p(log_p a) >= 1 (>= 2 at p = 2) on 160 random rational p-units")

for (a, p, B0) in ((3, 2, 3), (7, 3, 10), (2, 5, 6), (Fr(9, 25), 2, 15), (Fr(-7, 4), 3, 2)):
    x = iw_log(a, p, N)
    d = vp(x, p)
    # (i) integers u_n: exponent 1 with b = 1
    for n in range(d + 1, 60):
        u = x % p**n
        assert vp((x - u) % p**N, p) >= n and max(u, 1) <= p**n
    # (ii) exact denominators b = B0^n, p not dividing B0
    assert B0 % p != 0
    rad = radical(B0)
    worst = 0
    for n in range(1, 40):
        b = B0**n
        k = 0
        while p ** (k + 1) <= b: k += 1                 # k = floor(log_p b), exactly
        if k > N - 5: break
        # u = b x (mod p^k), u = 1 (mod rad)
        t = (b * x) % p**k
        u = (t + p**k * (((1 - t) * pow(p**k, -1, rad)) % rad)) % (rad * p**k)
        assert u % p**k == t and u % rad == 1 % rad and 0 <= u < rad * p**k
        assert gcd(u, b) == 1
        H = max(u, b)
        assert b <= H <= rad * b
        err_v = vp((b * x - u) % p**N, p)             # = v_p(x - u/b) since p does not divide b
        assert err_v >= k and b <= p ** (k + 1)        # error <= p^-k <= p/b
        worst = max(worst, (err_v * log(p)) / log(H) if H > 1 else 0)
    # (iii) numerator u = p^d fixed, b = p^d / x (mod p^k)
    eps = (x // p**d)
    for k in range(d, 50):
        if k == 0: continue
        b = pow(eps % p**k, -1, p**k) if p**k > 1 else 1
        assert b % p != 0 and gcd(p**d, b) == 1 and 1 <= b < p**k
        assert max(p**d, b) <= p**k
        assert vp((b * x - p**d) % p**N, p) >= min(k + d, N)
    # (iv) every reduced u/b with |x - u/b|_p < |x|_p has p not dividing b and v_p(u) = d
    for _ in range(300):
        b = rng.randrange(1, 5000); u = rng.randrange(-5000, 5000)
        if gcd(abs(u), b) != 1 or u == 0: continue
        if b % p == 0: continue
        if vp((b * x - u) % p**N, p) > d: assert vp(u, p) == d
    print(f"a={a}, p={p}: d=v_p(x)={d}; integer, exact-denominator (B0={B0}) and fixed-numerator constructions all verified")

# label-count limits used in Sections 11 and 14 (m = 2 example, exact lattice counts)
def counts(H, K, theta, A, w0, v0, w):
    m = len(w)
    M = 0; NA = 0
    amax = [floor(H / wi) for wi in w]
    for vec in itertools.product(*[range(x + 1) for x in amax]):
        wt = sum(w[i] * vec[i] for i in range(m))
        if wt / theta < H: M += K * ceil((H - wt / theta) / v0)
        if wt <= A * H: NA += 1
    return M, NA
K, theta, A, w0, w = 3, Fr(3, 5), Fr(4, 5), Fr(2), [5, 9]
v0 = 2 * K * theta**2 * w0
for H in (900, 3600, 14400):
    M, NA = counts(Fr(H), K, theta, A, w0, v0, w)
    r11 = Fr(K * (floor(Fr(H) / w0) + 1) * NA, M); r14 = Fr(K * (floor(Fr(H) / v0) + 1) * NA, M)
    print(f"H={H}: low-label ratio Sec.11 = {float(r11):.4f} (limit {float(3 * (v0 / w0) * (A / theta)**2):.4f} = 2(m+1)K A^m = {float(2 * 3 * K * A**2):.4f});"
          f"  Sec.14 = {float(r14):.4f} (limit (m+1)(A/theta)^m = {float(3 * (A / theta)**2):.4f})")
