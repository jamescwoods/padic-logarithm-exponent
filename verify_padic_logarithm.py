#!/usr/bin/env python3
"""Exact checks for the parameter example and three digit counts in the paper.

Run with Python 3.8 or later: python3 verify_padic_logarithm.py
"""

from fractions import Fraction as Q


def check_parameters():
    nu, omega, delta = Q(201, 100), Q(501, 1000), Q(1, 1000)
    theta, A = 1 - delta, 1 - omega * delta
    eta, C, B = Q(1, 10**7), Q(2001, 2000), Q(3997997, 4000000)
    F = 10**12
    gap = nu * (A * (1 - eta) - theta) - (1 - theta)
    e = min(gap, 1) / 10
    assert Q(1, 2) < omega < 1 - 1 / nu
    assert 0 < delta < 1 and 0 < eta < 1
    assert A**2 < theta < A and nu * (A - theta) > 1 - theta
    assert A / theta < C < 1 / A and A < B < min(1 / C, C * theta)
    assert gap > 0 and F > 2 / theta and nu / F < e
    print(f"nu={nu}, omega={omega}, delta={delta}, theta={theta}, A={A}")
    print(f"eta={eta}, C={C}, B={B}, F={F}, positive gap={gap}")


def log_residue(a, p, precision):
    """Iwasawa log of an integer p-unit modulo p**precision (p prime)."""
    assert precision > 0 and a % p != 0
    modulus = p**precision
    if p == 2:
        # The logarithm kills -1. Choose the sign giving a unit in 1+4Z_2.
        unit, power = (a if a % 4 == 1 else -a), 1
    else:
        # Fermat gives a**(p-1) in 1+pZ_p; division by p-1 is a unit.
        unit, power = a ** (p - 1), p - 1
    delta = unit - 1
    total = 0
    # v_p(k) <= k/2, so every omitted term has valuation >= precision.
    for k in range(1, 2 * precision):
        term = Q((-1) ** (k - 1) * delta**k, k)
        total += term.numerator * pow(term.denominator, -1, modulus)
    return total * pow(power, -1, modulus) % modulus


def check_digits(a, p, fraction, expected, precision=21):
    """Unit denominator lets us read the distance from b*log_p(a)-u."""
    u, b = fraction.numerator, fraction.denominator
    assert b % p and 0 <= expected < precision
    residual = (b * log_residue(a, p, precision) - u) % p**precision
    assert residual % p**expected == 0 and residual % p ** (expected + 1) != 0
    print(f"v_{p}({b}*log_{p}({a}) - ({u})) = {expected}")


if __name__ == "__main__":
    check_parameters()
    check_digits(3, 2, Q(-44, 25), 14)
    shared = Q(24, 49)
    check_digits(7, 2, shared, 6)
    check_digits(7, 3, shared, 4)
