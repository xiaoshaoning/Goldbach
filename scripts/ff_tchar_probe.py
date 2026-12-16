#!/usr/bin/env python3
"""Finite-field diagnostic for TChar: character-twisted Lambda x mu sums.

For small F_p[t], F=Q=t^n, irreducible modulus k of degree e, and
w(x)=Lambda(x) mu(Q-x), computes all Dirichlet characters chi mod k via
the cyclic unit group (A/k)^*:
  C(chi)=sum_{x in M_{<n}} w(x) chi(x)
and reports max_chi |C(chi)| / p^{n/2}.  Also computes
  T_F(k)=(1/phi(k)) sum_chi bar{chi}(F) C(chi)
for comparison.  Finite diagnostic only.
"""
import numpy as np
import sys
sys.path.insert(0, 'scripts')
from smallff import SmallField
import ff_gram as fg


def poly_to_tuple(a, e):
    return tuple([a[i] if i < len(a) else 0 for i in range(e)])


def find_irreducible(p, e, maxdeg=5):
    irr = fg.monic_irreducibles(p, maxdeg)
    for q in irr:
        if len(q) - 1 == e:
            return q
    raise RuntimeError("no irreducible")



def pgcdp(a, b, p):
    x, y = fg.ptrim(a), fg.ptrim(b)
    while y != [0]:
        _, r = fg.pdivmod(x, y, p)
        x, y = y, r
    return x

def primitive_element(p, k, e):
    # elements are residue polynomials degree<e; find generator of cyclic units
    units = []
    import itertools
    for coeffs in itertools.product(range(p), repeat=e):
        a = list(coeffs)
        g = pgcdp(a, k, p)
        if len(g) == 1:
            units.append(a)
    q = p ** e
    order = q - 1
    # factor order
    fac = []
    m = order
    d = 2
    while d * d <= m:
        if m % d == 0:
            fac.append(d)
            while m % d == 0:
                m //= d
        d += 1
    if m > 1:
        fac.append(m)
    for cand in units:
        if len(cand) == 1 and cand[0] == 0:
            continue
        ok = True
        for r in fac:
            # cand^(order/r) mod k != 1
            exp = order // r
            res = [1]
            # binary power via pmod/poly mul
            b = cand[:]
            eexp = exp
            # simple square-multiply using ff_gram pdivmod
            while eexp:
                if eexp & 1:
                    tmp = [0] * (len(res) + len(b) - 1)
                    for i, x in enumerate(res):
                        for j, y in enumerate(b):
                            tmp[i + j] = (tmp[i + j] + x * y) % p
                    res = fg.pmod(tmp, k, p)
                tmp = [0] * (2 * len(b) - 1)
                for i, x in enumerate(b):
                    for j, y in enumerate(b):
                        tmp[i + j] = (tmp[i + j] + x * y) % p
                b = fg.pmod(tmp, k, p)
                eexp >>= 1
            if res == [1]:
                ok = False
                break
        if ok:
            return cand, units
    raise RuntimeError("no primitive element")


def char_max(p, n, e):
    field = SmallField(p, n)
    # generic monic F: t^n + t^{n-1} + 1 (avoid sparse t^n degeneracy)
    Q = [0] * (n + 1)
    Q[n] = 1
    Q[n - 1] = 1
    Q[0] = 1
    k = find_irreducible(p, e, n + 1)
    gen, units = primitive_element(p, k, e)
    order = p ** e - 1
    # discrete log table of unit residues mod k
    logmap = {}
    cur = [1]
    for t in range(order):
        key = poly_to_tuple(cur, e)
        logmap[key] = t
        # cur *= gen mod k
        tmp = [0] * (len(cur) + len(gen) - 1)
        for i, x in enumerate(cur):
            for j, y in enumerate(gen):
                tmp[i + j] = (tmp[i + j] + x * y) % p
        cur = fg.pmod(tmp, k, p)
    weights = np.zeros(order, dtype=complex)
    for d in range(n):
        lam_d = field.lam[d]
        for idx, x in enumerate(field.polys[d]):
            lam = lam_d[idx]
            if not lam:
                continue
            y = field.sub(Q, x)
            mu_y = field.mu[n][field.encode(y)]
            if not mu_y:
                continue
            # x mod k
            xr = fg.pmod(x, k, p)
            if len(xr) == 1 and xr[0] == 0:
                continue
            key = poly_to_tuple(xr, e)
            t = logmap.get(key)
            if t is None:
                continue
            weights[t] += lam * mu_y
    C = np.fft.fft(weights)
    maxC = float(np.max(np.abs(C)))
    # compute T_F(k): character sum with phase chi(F)
    # F=Q=t^n mod k
    Fr = fg.pmod(Q, k, p)
    keyF = poly_to_tuple(Fr, e)
    tF = logmap.get(keyF)
    if tF is None:
        TF = 0.0
    else:
        # (1/order) sum_j bar{chi_j(F)} C_j = (1/order) sum_j exp(+2pi i j tF/order) C_j
        # C_j = sum_t weights[t] exp(-2pi i j t/order)
        # sum_j exp(2pi i j tF/order) C_j /order = weights[tF]
        # check sign and return theoretical T
        TF = abs(weights[tF])
    diag_char = float(np.sum(np.abs(C) ** 2) / order ** 2)
    cross_char = TF ** 2 - diag_char
    return maxC, TF, order, len(k) - 1, diag_char, cross_char


def main():
    print("p  n  e   order   max|C|/p^(n/2)   |T_F(k)|/p^((n-e)/2)   diag/cross")
    for p, n, e in [(3, 3, 1), (3, 4, 2), (3, 5, 2),
                    (3, 6, 3), (3, 7, 3), (3, 8, 3), (3, 9, 3),
                    (5, 3, 1), (5, 4, 2), (5, 5, 2)]:
        maxC, TF, order, _, diag, cross = char_max(p, n, e)
        print(f"{p}  {n}  {e}  {order:6d}   {maxC / p**(n/2):18.3f}   "
              f"{TF / p**((n-e)/2):21.3f}   diag={diag:.4f} cross={cross:.4f}")
    print("TCHAR FINITE PROBE COMPLETED")


if __name__ == "__main__":
    main()
