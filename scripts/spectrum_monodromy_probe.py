"""Fourier-spectrum and factorization-type (monodromy) diagnostics for S(Q).

Part A: exhaustive additive Fourier transform of S(Q)=sum_{h in M_D} mu(Q-h)
over coefficient space of monic Q degree d over F_p.
Part B: empirical irreducible-factorization cycle types of Q-h compared with
the S_d Chebotarev distribution.
Evidence only; finite cases cannot prove uniform monodromy or cancellation.
"""
import math
import sys
from collections import Counter

import numpy as np

sys.path.insert(0, '.')
import ff_gram as fg
from smallff import SmallField


def S_table(field, p, d, D):
    hs = field.polys[D]
    Qs = field.polys[d]
    vals = np.zeros(p ** d, dtype=float)
    for Q in Qs:
        idx = field.encode(Q)
        S = 0
        for h in hs:
            f = field.sub(Q, h)
            S += field.mu[d][field.encode(f)]
        vals[idx] = S
    return vals


def fourier_analysis(vals, p, d):
    arr = vals.reshape((p,) * d)
    F = np.fft.fftn(arr)
    energy = np.abs(F) ** 2
    total = float(np.sum(energy))
    if total == 0:
        return None
    # frequency vectors in base p; reshape corresponds axes q0..q_{d-1}
    idx = np.indices((p,) * d)
    weight = np.zeros((p,) * d, dtype=int)
    for ax in range(d):
        weight += (idx[ax] != 0)
    f0 = float(energy[weight == 0].sum() / total)
    f1 = float(energy[weight <= 1].sum() / total)
    f2 = float(energy[weight <= 2].sum() / total)
    top = float(energy.max() / total)
    return f0, f1, f2, top, weight, energy


def partitions(n, maxpart=None):
    if n == 0:
        yield ()
        return
    maxpart = n if maxpart is None else min(n, maxpart)
    for k in range(maxpart, 0, -1):
        for rest in partitions(n - k, k):
            yield (k,) + rest


def sd_probability(part):
    # part is sorted tuple of cycle lengths; S_d probability
    c = Counter(part)
    den = 1
    for length, mult in c.items():
        den *= (length ** mult) * math.factorial(mult)
    return 1.0 / den


def factor_type(f, p, irr):
    x = list(f)
    degs = []
    for P in irr:
        degP = len(P) - 1
        if degP > len(x) - 1:
            break
        while fg.pmod(x, P, p) == [0]:
            x, _ = fg.pdivmod(x, P, p)
            degs.append(degP)
        if len(x) == 1:
            break
    if len(x) > 1:
        degs.append(len(x) - 1)
    return tuple(sorted(degs, reverse=True))


def cycle_check(p, d, D):
    field = SmallField(p, max(d, D))
    irr = sorted(fg.monic_irreducibles(p, d), key=lambda f: len(f))
    counts = Counter()
    total = 0
    for Q in field.polys[d]:
        for h in field.polys[D]:
            f = field.sub(Q, h)
            typ = factor_type(f, p, irr)
            counts[typ] += 1
            total += 1
    parts = list(partitions(d))
    emp = {t: c / total for t, c in counts.items()}
    exp = {t: sd_probability(t) for t in parts}
    tv = 0.5 * sum(abs(emp.get(t, 0.0) - exp.get(t, 0.0)) for t in parts)
    print(f"  p={p} d={d} D={D} pairs={total} "
          f"TV(emp,S_d)={tv:.3f}")
    # print top empirical types vs S_d expectation
    top = sorted(counts, key=lambda t: -counts[t])[:4]
    for t in top:
        print(f"    type={t} emp={emp[t]:.3f} S_d={exp[t]:.3f}")


def main():
    print("Additive Fourier spectrum of S(Q) (energy by frequency Hamming weight):")
    print(f"{'p':>2} {'d':>2} {'D':>2} {'max|S|':>6} "
          f"{'E/f0':>6} {'E<=1':>6} {'E<=2':>6} {'topFrac':>7}")
    for p, d, D in [
        (3, 4, 1), (3, 4, 2), (3, 5, 2), (3, 5, 3),
        (5, 3, 1), (5, 4, 2),
    ]:
        field = SmallField(p, max(d, D))
        vals = S_table(field, p, d, D)
        res = fourier_analysis(vals, p, d)
        if res is None:
            continue
        f0, f1, f2, top, _, _ = res
        print(f"{p:2d} {d:2d} {D:2d} {int(np.max(np.abs(vals))):6d} "
              f"{f0:6.3f} {f1:6.3f} {f2:6.3f} {top:7.3f}")

    print("\nFactorization-type frequencies vs S_d Chebotarev:")
    for p, d, D in [
        (3, 4, 1), (3, 4, 2),
        (3, 5, 2),
        (5, 3, 1), (5, 4, 2),
    ]:
        cycle_check(p, d, D)


if __name__ == "__main__":
    main()
