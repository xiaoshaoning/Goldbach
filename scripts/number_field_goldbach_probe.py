#!/usr/bin/env python3
"""Finite evidence for Goldbach/twin local obstructions in number fields.

Tests the Gaussian integers Z[i] and Eisenstein integers Z[w] (w^2+w+1=0):
- enumerate prime elements in a coordinate box;
- check which targets in a smaller box are sums of two prime elements;
- separate locally admissible targets from local-obstruction residue classes;
- test twin-prime shifts delta and verify the norm-2 local obstruction
  (Z[i]) versus absence of norm-2 prime ideals (Z[w]).
Finite diagnostic only; no proof of Goldbach/twin in number fields.
"""
import math


def is_prime(n):
    if n < 2:
        return False
    if n % 2 == 0:
        return n == 2
    d = 3
    while d * d <= n:
        if n % d == 0:
            return False
        d += 2
    return True


def units_gaussian():
    return [(1, 0), (-1, 0), (0, 1), (0, -1)]


def units_eisenstein():
    # w satisfies w^2 = -w - 1; multiply (a,b) by w: (a+bw)w = -b + (a-b)w
    return [(1, 0), (-1, 0), (0, 1), (0, -1), (1, -1), (-1, 1)]


def gaussian_primes(R):
    primes = set()
    for a in range(-R, R + 1):
        for b in range(-R, R + 1):
            if a == 0 and b == 0:
                continue
            n = a * a + b * b
            if a == 0 or b == 0:
                m = abs(a if a != 0 else b)
                if is_prime(m) and m % 4 == 3:
                    primes.add((a, b))
            elif is_prime(n):
                primes.add((a, b))
    return primes


def norm_eisenstein(a, b):
    return a * a - a * b + b * b


def eisenstein_primes(R):
    primes = set()
    for a in range(-R, R + 1):
        for b in range(-R, R + 1):
            if a == 0 and b == 0:
                continue
            n = norm_eisenstein(a, b)
            if is_prime(n):
                # prime norm is 3 (ramified) or ==1 mod 3
                primes.add((a, b))
            elif n >= 4:
                p = int(round(math.isqrt(n)))
                if p * p == n and is_prime(p) and p % 3 == 2:
                    primes.add((a, b))
    return primes


def add(x, y):
    return (x[0] + y[0], x[1] + y[1])


def sub(x, y):
    return (x[0] - y[0], x[1] - y[1])


def test_additive(name, primes, box, norm_fn, admissible):
    P = primes
    failures = []
    admissible_failures = []
    for a in range(-box, box + 1):
        for b in range(-box, box + 1):
            z = (a, b)
            if z == (0, 0):
                continue
            # bounded search: p in prime set, q = z-p
            ok = any(sub(z, p) in P for p in P)
            if not ok:
                failures.append(z)
                if admissible(z):
                    admissible_failures.append(z)
    print(f"\n{name}: primes={len(P)}, box={box}, targets={ (2*box+1)**2 -1 }")
    print(f"  all failures={len(failures)}; admissible failures={len(admissible_failures)}")
    norms_fail = sorted(norm_fn(a, b) for a, b in admissible_failures)
    print(f"  admissible failures (first 15)={admissible_failures[:15]}")
    print(f"  admissible failure norms (first 20)={norms_fail[:20]}, max={max(norms_fail) if norms_fail else 0}")
    # Check whether every inadmissible target can only use the norm-2 prime
    bad_residue = [z for z in failures if not admissible(z)]
    print(f"  inadmissible failures={len(bad_residue)}")
    return failures, admissible_failures


def test_additive_large(name, primes, box, norm_fn, admissible, exclude_norm_le):
    """Same test, excluding prime elements of norm <= exclude_norm_le
    (removing the small local prime at norm 2)."""
    P = set(p for p in primes if norm_fn(*p) > exclude_norm_le)
    failures = []
    admissible_failures = []
    for a in range(-box, box + 1):
        for b in range(-box, box + 1):
            z = (a, b)
            if z == (0, 0):
                continue
            ok = any(sub(z, p) in P for p in P)
            if not ok:
                failures.append(z)
                if admissible(z):
                    admissible_failures.append(z)
    print(f"\n{name} excluding norm<={exclude_norm_le}: large primes={len(P)}")
    print(f"  failures={len(failures)}; admissible failures={len(admissible_failures)}")
    print(f"  failure residue counts: admissible={sum(1 for z in failures if admissible(z))}, "
          f"inadmissible={sum(1 for z in failures if not admissible(z))}")


def test_twins(name, primes, shifts, box, norm_fn, is_divisible_by_norm2=None):
    print(f"\n{name} twin-pair scan in box {box}:")
    for delta in shifts:
        count = 0
        big_count = 0
        examples = []
        for p in primes:
            if max(abs(p[0]), abs(p[1])) > box:
                continue
            q = add(p, delta)
            if q in primes:
                count += 1
                if norm_fn(*p) > 10 and norm_fn(*q) > 10:
                    big_count += 1
                if len(examples) < 5:
                    examples.append((p, q))
        print(f"  delta={delta}: pairs={count} (both norm>10: {big_count}) examples={examples}")


def main():
    R = 24
    B = 8
    gp = gaussian_primes(R)
    def gauss_admissible(z):
        # mod (1+i): a+b even = residue 0; admissible for sum of two odd primes
        return (z[0] + z[1]) % 2 == 0
    test_additive("Gaussian Z[i]", gp, B, lambda a,b: a*a+b*b, gauss_admissible)
    test_additive_large("Gaussian Z[i]", gp, B, lambda a,b: a*a+b*b,
                        gauss_admissible, 2)
    # twin shifts: admissible iff delta divisible by (1+i), i.e. a+b even
    test_twins("Gaussian Z[i]", gp, [(2,0),(1,0),(1,1),(2,1),(2,2)], 6,
               lambda a,b: a*a+b*b)

    ep = eisenstein_primes(R)
    # No prime ideal of norm 2, and every residue mod primes of norm >=3
    # is a sum of two nonzero residues; mark all admissible.
    test_additive("Eisenstein Z[w]", ep, B,
                  lambda a,b: norm_eisenstein(a,b), lambda z: True)
    # remove the ramified prime of norm 3 as a local small prime check
    test_additive_large("Eisenstein Z[w]", ep, B,
                        lambda a,b: norm_eisenstein(a,b), lambda z: True, 3)
    test_twins("Eisenstein Z[w]", ep, [(1,0),(2,0),(1,1),(2,1),(1,2)], 6,
               lambda a,b: norm_eisenstein(a,b))


if __name__ == "__main__":
    main()
