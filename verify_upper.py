#!/usr/bin/env python3
"""Finite regressions for the Euclidean support upper bound, Python 3.12.

Run python3.12 -B verify_upper.py. All comparisons are exact.
These examples test transformations, conditional counting and a concrete
convex function. They do not prove the Poisson coupling, the concentration
inequality for every function, the Ramsey passage or the support theorem.
"""
from fractions import Fraction as Q
from itertools import accumulate, product


def check(ok, message):
    if not ok:
        raise AssertionError(message)


def dilation():
    # B=16, gamma=1/8, L=128 log 2, b=1/16, s=j/16.
    # Omit the same positive profile normalization c_B on both sides.
    def profile(j):
        return 2 ** max(0, min(4, j, 16-j)) - 1

    def x(j):
        return Q(2) ** (8*(j-16)-4)

    def intensity(width, a, b):
        return width * (1/a - 1/b)  # common factor 1/L omitted

    cells = 0
    for k in (0, 1, 2, 4, 8, 15, 16, 20):
        q = Q(2) ** (-8*k)
        for j in range(-k-1, 18):
            # In new coordinates s=j/16 comes from old (j+k)/16.
            check(q*x(j+k) == x(j), "shift direction")
            check(intensity(1, x(j+k), x(j+k+1)) ==
                  intensity(q, x(j), x(j+1)), "dilated rectangle mass")
            u, v = profile(j), profile(j+k)
            check(abs(v-u) <= (2**k-1)*(min(u, v)+1), "two-sided taper")
            cells += 1
        union = set(range(16)) | set(range(-k, 16-k))
        check(len(union) == 16 + min(k, 16), "union of log-size supports")
    return cells


def collision():
    # Condition on N labelled independent points assigning slots uniformly.
    # Any choice of one survivor per occupied slot obeys the same bound.
    count = 0
    for slots in (2, 3, 4):
        for n in range(7):
            sums = lost = 0
            weights = [(i+1)**2 for i in range(n)]
            for assignment in product(range(slots), repeat=n):
                discarded = sum(w for i, w in enumerate(weights)
                                if assignment[i] in assignment[:i])
                ordered = sum(w*(assignment.count(assignment[i])-1)
                              for i, w in enumerate(weights))
                check(discarded <= ordered, "ordered collision bound")
                sums += ordered
                lost += n-len(set(assignment))
                count += 1
            check(Q(sums, slots**n) == Q((n-1)*sum(weights), slots),
                  "conditional weighted collision expectation")
            check(Q(lost, slots**n) == n-slots*(1-Q(slots-1, slots)**n),
                  "conditional expected discarded count")
    return count


def prefix_norm(v):
    return max(map(abs, accumulate(v)), default=0)


def twice_infimum(v, j):
    # Minimize max |prefix| over the entire interval -1 <= v[j] <= 1.
    sums = list(accumulate(v[:j] + (0,) + v[j+1:]))
    a, b = min(sums[j:]), max(sums[j:])
    shift2 = min(2, max(-2, -a-b))
    return max(2*prefix_norm(v[:j]), 2*b+shift2, -2*a-shift2)


def concentration():
    # This norm is sensitive to order and signs, and ignores inserted zeros.
    # On R^4 its Euclidean Lipschitz bound is B=2. Here r=1.
    d = 4
    states = list(product((-1, 0, 1), repeat=d))
    records = []
    for v in states:
        f = prefix_norm(v)
        h = [twice_infimum(v, j) for j in range(d)]
        check(all(0 <= 2*f-u <= 4 for u in h), "coordinate deficit")
        check(sum((2*f-u)**2 for u in h) <= 16*d, "squared deficits")
        records.append((2*f, h))
    # t = +/- 4 log(101/100), so 4/101 <= |t| <= 4/100 < 1/(4Br).
    # All exponentials are rational. Use the smaller |t| bound on the RHS.
    for a in (Q(101, 100), Q(100, 101)):
        ys = [a**f for f, _ in records]
        mean = sum(ys)/len(ys)
        variance = sum((y-mean)**2 for y in ys)/len(ys)
        tensor = sum((a**f-a**u)**2 for f, h in records for u in h)/len(ys)
        limit = 2*Q(4, 101)**2*d*sum(y*y for y in ys)/len(ys)
        check(0 < variance <= tensor <= limit, "two-sided variance step")
    # Independent contractions in the phase average. This would be false
    # for the pointwise norm, for instance on (1,-1,1) and (1,0,1).
    def phase_sum(v):
        return sum(prefix_norm(tuple(x*s for x, s in zip(v, signs)))
                   for signs in product((-1, 1), repeat=d))
    table = {v: phase_sum(v) for v in product(range(3), repeat=d)}
    for v, value in table.items():
        for j, entry in enumerate(v):
            if entry:
                w = v[:j] + (entry-1,) + v[j+1:]
                check(table[w] <= value, "contraction after sign averaging")
    return len(states)


if __name__ == "__main__":
    print(f"PASS: {dilation()} exact dilation and taper cells")
    print(f"PASS: {collision()} slot assignments including the empty list")
    print(f"PASS: {concentration()} product states, both signs of t, phase contractions")

