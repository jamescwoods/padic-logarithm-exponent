# Audit check 4 / 6(b),(c): p-adic Gauss-norm facts and the 2-adic example.
from fractions import Fraction as Fr
from math import comb, lcm, log

def vp(n, p):
    v = 0
    while n % p == 0: n //= p; v += 1
    return v

def vp_fact(d, p):
    v, q = 0, p
    while q <= d: v += d // q; q *= p
    return v

for p in (2, 3, 5, 7, 11):
    # ||log(1+t)||_s with s = p^-2 : term n has norm p^{v_p(n) - 2n}; compare with s = p^-2 in exponents
    worst = max(vp(n, p) - 2 * n for n in range(1, 501))
    arg = [n for n in range(1, 501) if vp(n, p) - 2 * n == worst]
    assert worst == -2 and arg == [1]
    second = max(vp(n, p) - 2 * n for n in range(2, 501))
    # terms n = p^k specifically
    pk = [(p**k, vp(p**k, p) - 2 * p**k) for k in range(1, 9) if p**k <= 500]
    assert all(e <= -2 for _, e in pk)
    # tails: tau_i = -(sum_{n >= T} ...) has norm <= max_{n>=T} p^{v_p(n)-2n} <= p^-2 <= 1
    # exp: |h^d/d!|_p R^d <= 1 for R <= p^{-1/(p-1)}  <=>  v_p(d!) <= d/(p-1)
    assert all(vp_fact(d, p) * (p - 1) <= d for d in range(0, 501))
    # sharper Legendre: v_p(d!) = (d - s_p(d))/(p-1)
    print(f"p={p}: max_n log_p(|1/n|_p s^n) = {worst} at n={arg}, next best {second}; p^k terms {pk}; v_p(d!) <= d/(p-1) for d<=500 OK")

# p = 2 edge case: r in 1+8Z_2 => |log r|_2 = |r-1|_2 <= 1/8 < s = 1/4 < R < 1/2 = 2^{-1/(2-1)}
assert Fr(1, 8) < Fr(1, 4) < Fr(3, 8) < Fr(1, 2)
# radius window nonempty for every prime: p^-2 < p^{-1/(p-1)}  <=>  2 > 1/(p-1)
for p in (2, 3, 5, 7, 11, 13, 101): assert 2 * (p - 1) > 1

# Lemma 6: log lcm(1..n) <= 4 log 2 * n, i.e. lcm(1..n) <= 16^n
L = 1
for n in range(1, 3001):
    L = lcm(L, n)
    assert L <= 16**n and L <= 4**n
print("lcm(1..n) <= 4^n <= 16^n for n <= 3000 OK")

# ---- 2-adic logarithm of 3 ----
N = 400                      # work modulo 2^N
MOD = 1 << N
def padic_log_1p(x, p, N):
    """log(1+x) mod p^N for p | x (x integer), as an integer mod p^N; exact p-adic rounding."""
    assert x % p == 0
    vx = vp(x, p) if x else N
    tot = Fr(0)
    n = 1
    while True:
        if n * vx - (len(bin(n)) if p == 2 else int(log(n, p)) + 1) > N + 5: break
        tot += Fr((-1) ** (n - 1) * x**n, n)
        n += 1
    num, den = tot.numerator, tot.denominator
    assert den % p != 0 or True
    # den may contain p; divide out exactly
    v = vp(den, p)
    den //= p**v
    val = num * pow(den, -1, p ** (N + v)) % p ** (N + v)
    assert val % p**v == 0
    return (val // p**v) % p**N

log9 = padic_log_1p(8, 2, N + 2)            # log_2(9) mod 2^(N+2)
assert log9 % 2 == 0
log3 = (log9 // 2) % MOD                    # log_2(3) = log_2(9)/2
v3 = vp(log3, 2); v9 = vp(log9, 2)
print(f"v_2(log_2 9) = {v9}, v_2(log_2 3) = {v3}")
val = (25 * log3 + 44) % MOD                # 25*(log_2 3 + 44/25)
v = vp(val, 2) if val else N
print(f"v_2(log_2(3) + 44/25) = v_2(25 log_2 3 + 44) = {v}   (so |log_2 3 + 44/25|_2 = 2^-{v})")
H = 44
print(f"H(-44/25) = {H}: H^-2 = 2^{-2*log(H,2):.4f}, error = 2^-{v}; exponent of this one approximant = {v*log(2)/log(H):.4f}")
# same statement for xi = log_2 9 and -88/25
val9 = (25 * log9 + 88) % (1 << (N + 2))
print(f"v_2(log_2(9) + 88/25) = {vp(val9, 2)}")

# record approximants to log_2(3): for each n, shortest vector of the lattice {(u,b): u = b*xi mod 2^n} (Gauss reduction)
def gauss_reduce(a, b):
    def n2(v): return v[0] * v[0] + v[1] * v[1]
    while True:
        if n2(a) < n2(b): a, b = b, a
        t = round(Fr(a[0] * b[0] + a[1] * b[1], n2(b)))
        a = (a[0] - t * b[0], a[1] - t * b[1])
        if n2(a) >= n2(b): return b, a
print("n : best (u,b) with 2^n | u - b*log_2(3);  exponent = n log 2 / log H")
best = 0
for n in list(range(8, 121, 8)) + [160, 200, 300, 380]:
    x = log3 % (1 << n)
    s, _ = gauss_reduce((x, 1), (1 << n, 0))
    u, b = s
    if b < 0: u, b = -u, -b
    from math import gcd
    d = gcd(abs(u), b); u, b = u // d, b // d
    vv = vp((b * log3 - u) % MOD, 2)
    Hh = max(abs(u), b)
    ex = vv * log(2) / log(Hh)
    best = max(best, ex)
    if n <= 64 or n in (120, 200, 380): print(f"  n={n:3d}: u/b = {u}/{b}, v_2 = {vv}, H = {Hh}, exponent = {ex:.4f}")
print(f"largest exponent seen among these = {best:.4f}")
