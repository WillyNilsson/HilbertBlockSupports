#!/usr/bin/env python3
"""Exact finite checks for the dyadic perturbation J on a disjoint pair.

Inputs are squared coordinate moduli and rational transition times. The
second block may have missing mass (a diffuse tail). All sums over dyadic
levels use the full geometric tail. This diagnostic does not establish
compactness, convergence of derivatives, or any general obstruction.
"""
from fractions import Fraction as F
from math import isqrt


def threshold(square):
    """Dyadic threshold at equality, or zero."""
    if not square:
        return F(0)
    u = F(1, 2)
    while u*u > square:
        u /= 2
    return u if u*u == square else F(0)


def jumps(p, r, t2):
    """Positive and negative jump magnitudes, checked in two coordinates."""
    assert sum(p) == 1 and sum(r) <= 1 and t2 > 0
    q = t2 / (1 + t2)
    jp = jm = jq = F(0)
    for sign, mass, weight in ((1, p, q), (-1, r, 1-q)):
        for v in mass:
            u = threshold(v*weight)
            if u:
                # The jump in G'' for G(q)=J(sqrt(q)x+sqrt(1-q)y).
                jq += sign * v*v / (2*u)
                if sign > 0:
                    jp += 2*u*v / (1+t2)**2
                else:
                    jm += 2*u*v*t2 / (1+t2)**2
    # J(tx+y)=(1+t^2) G(t^2/(1+t^2)).
    assert jp - jm == 4*q*(1-q)**2 * jq
    return jp, jm


def value_interval(p, r, t):
    """Rational enclosure of J(tx+y) via exact sums and integer square roots."""
    scale = 10**60
    R2 = 1+t*t
    lo = hi = F(0)
    for c2 in [v*t*t for v in p] + list(r):
        if not c2:
            continue
        u = F(1, 2)
        while u*u*R2 >= c2:
            u /= 2
        # Sum_{tau=u,u/2,...} tau*(c-tau*R)^2.
        a = 2*u*c2 + F(8, 7)*u**3*R2
        b = F(8, 3)*u*u
        scaled = c2*R2*scale**2
        m = isqrt(scaled.numerator // scaled.denominator)
        lo += a - b*F(m+1, scale)
        hi += a - b*F(m, scale)
    return lo, hi


def check_case(name, p, r, t, sign):
    jp, jm = jumps(p, r, t*t)
    j = jp-jm
    assert (j > 0) - (j < 0) == sign and jp > 0
    if sum(r) > 0:
        assert jm > 0
    # Right second difference minus left second difference. This checks
    # a finite secant, not a bound for the error as the step tends to zero.
    h = F(1, 10**14)
    lo = hi = F(0)
    for k, coeff in ((2, 1), (1, -2), (-1, 2), (-2, -1)):
        a, b = value_interval(p, r, t + k*h)
        lo += min(coeff*a, coeff*b)
        hi += max(coeff*a, coeff*b)
    err = max(abs(lo/h**2-j), abs(hi/h**2-j))
    assert err < F(1, 10**10), (name, err)
    print(f"{name}: jump {jp} - {jm} = {j}, secant within 1e-10")


def main():
    half = [F(1, 2)]*2
    check_case("complete cancellation", half, half, F(1), 0)
    check_case("opposite sign", [F(5, 64), F(59, 64)],
               [F(5, 16), F(11, 16)], F(1, 2), -1)
    check_case("partial cancellation", [F(5, 16), F(11, 16)],
               [F(5, 16), F(11, 16)], F(1, 2), 1)
    check_case("many simultaneous levels", half,
               [F(2, 4**j) for j in range(1, 17)], F(1), 1)
    check_case("diffuse second block", half, [], F(1), 1)
    # Force many exact y-side ties at a fine activation of the largest
    # x-coordinate. Fill the unused y-mass with one more coordinate.
    total = 0
    for K in (1, 2, 3, 5, 8, 12, 31):
        for p in ([F(1, K)]*K,
                  [F(2*i, K*(K+1)) for i in range(1, K+1)]):
            u = F(1, 2)
            while u > F(1, 2*K*K):
                u /= 2
            for _ in range(5):
                t2 = u*u/(max(p)-u*u)
                r = [(1+t2)/4**j for j in range(1, 14)]
                r.append(1-sum(r))
                jp, jm = jumps(p, r, t2)
                assert 0 < 3*jm <= jp
                total += 1
                u /= 2
    print(f"{total} fine transitions retained at least 2/3 of the positive jump.")


if __name__ == "__main__":
    main()
