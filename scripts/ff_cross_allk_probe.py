#!/usr/bin/env python3
"""Finite all-squarefree-k check of S2 = diag_char + cross_char.

For small F_p[t], generic F, modulus degree e, sums over ALL monic
squarefree k of degree e:
  S2 = sum_k |T_F(k)|^2,
  diag_char = sum_k (1/phi(k)) sum_{a unit mod k} |sum_{x==a mod k} w(x)|^2,
  cross_char = S2 - diag_char,
where w(x)=Lambda(x)mu(F-x).  Note character-diagonal equals the
all-unit-residue energy divided by phi(k); no character enumeration is
needed.  Finite diagnostic only.
"""
import sys
sys.path.insert(0, 'scripts')
from smallff import SmallField
import ff_gram as fg


def pmod_tuple(a, k, p, e):
    r = fg.pmod(a, k, p)
    return tuple([r[i] if i < len(r) else 0 for i in range(e)])


def is_unit(a, k, p):
    x, y = fg.ptrim(a), fg.ptrim(k)
    while y != [0]:
        _, rr = fg.pdivmod(x, y, p)
        x, y = y, rr
    return len(x) == 1 and x[0] != 0


def run(p, n, e):
    field = SmallField(p, n)
    F = [0] * (n + 1)
    F[n] = 1
    F[n - 1] = 1
    F[0] = 1
    # collect w(x) for monic x deg < n
    wlist = []
    for d in range(n):
        for idx, x in enumerate(field.polys[d]):
            lam = field.lam[d][idx]
            if not lam:
                continue
            y = field.sub(F, x)
            mu_y = field.mu[n][field.encode(y)]
            if mu_y:
                wlist.append((x, lam * mu_y))
    S2 = 0.0
    diag = 0.0
    nk = 0
    for idx, k in enumerate(field.polys[e]):
        if field.mu[e][idx] == 0:
            continue
        if not is_unit(F, k, p):
            continue
        nk += 1
        # phi(k) = number of units mod k
        # accumulate weights by residue tuple mod k
        sums = {}
        for x, w in wlist:
            if not is_unit(x, k, p):
                continue
            key = pmod_tuple(x, k, p, e)
            sums[key] = sums.get(key, 0) + w
        phi = field.phi[e][idx]
        # T_F(k): residue of F mod k
        keyF = pmod_tuple(F, k, p, e)
        TF = sums.get(keyF, 0)
        S2 += TF * TF
        diag += sum(v * v for v in sums.values()) / phi
    cross = S2 - diag
    return nk, S2, diag, cross


def main():
    print("p n e #k   S2/q^n   diag/q^n  cross/q^n  cross/S2")
    for p, n, e in [(3, 4, 1), (3, 4, 2), (3, 5, 1), (3, 5, 2),
                    (3, 6, 2), (3, 6, 3)]:
        nk, S2, diag, cross = run(p, n, e)
        qn = p ** n
        ratio = cross / S2 if S2 else 0.0
        print(f"{p} {n} {e} {nk:3d}  {S2/qn:8.3f}  {diag/qn:8.3f}  "
              f"{cross/qn:9.3f}  {ratio:8.3f}")
    print("ALL-K CROSS-CHARACTER PROBE COMPLETED")


if __name__ == "__main__":
    main()
