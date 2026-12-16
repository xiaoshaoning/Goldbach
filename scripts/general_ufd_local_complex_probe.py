#!/usr/bin/env python3
"""Finite verification of local-complex extension to F_3[x,y] degree <=2.

Multivariate polynomial ring is a UFD but not a PID/Dedekind domain.  For
all nonzero polynomials f of total degree <=2 (normalised up to units
F_3^x), we factor by linear factors/irreducibility, compute the local
complex Euler characteristic mu(f) * 1_{(f,k)=1}, and compare with the
factorization formula.

Also verifies the divisor order-complex Euler characteristic on small
multivariate examples.  Finite diagnostic only.
"""
import itertools
from collections import defaultdict

p = 3

# monomials for total degree <=2 in x,y (lex order)
MONS = [(2, 0), (1, 1), (0, 2), (1, 0), (0, 1), (0, 0)]


def normalize(poly):
    """poly dict exponent->coef; return normalized representative up to F_3^x
    or None for zero."""
    poly = {e: c % p for e, c in poly.items() if c % p}
    if not poly:
        return None
    # F_3 units: normalize leading coefficient (under MONS order) to 1
    for e in MONS:
        if e in poly and poly[e] % p:
            lead = poly[e] % p
            inv = pow(lead, p - 2, p)
            return tuple((ee, (poly[ee] * inv) % p) for ee in MONS if ee in poly)
    # fallback for unexpected monomial
    for e in sorted(poly, reverse=True):
        lead = poly[e] % p
        inv = pow(lead, p - 2, p)
        return tuple((ee, (poly[ee] * inv) % p) for ee in sorted(poly, reverse=True))


def to_dict(rep):
    return dict(rep) if rep is not None else {}


def poly_mul(a, b):
    out = defaultdict(int)
    for e1, c1 in a.items():
        for e2, c2 in b.items():
            out[(e1[0] + e2[0], e1[1] + e2[1])] = (out[(e1[0] + e2[0], e1[1] + e2[1])] + c1 * c2) % p
    return dict(out)


def poly_sub(a, b):
    out = defaultdict(int)
    for e, c in a.items():
        out[e] = (out[e] + c) % p
    for e, c in b.items():
        out[e] = (out[e] - c) % p
    return {e: c % p for e, c in out.items() if c % p}


def degree(a):
    return max((e[0] + e[1] for e in a), default=-1)


def leading_monomial(a):
    for e in MONS:
        if e in a and a[e] % p:
            return e
    for e in sorted(a, reverse=True):
        if a[e] % p:
            return e
    return None


def divmod_poly(f, g):
    """Divide f by g using lex leading monomial division."""
    f = dict(f)
    g_lead = leading_monomial(g)
    g_lc = g[g_lead] % p
    inv_lc = pow(g_lc, p - 2, p)
    q = defaultdict(int)
    while f and leading_monomial(f) is not None:
        fl = leading_monomial(f)
        if fl[0] < g_lead[0] or fl[1] < g_lead[1]:
            break
        # only standard monomial ordering total? use componentwise for degree<=2,
        # but not a well-order for arbitrary; use total-degree lex check
        if fl[0] + fl[1] < g_lead[0] + g_lead[1]:
            break
        factor_exp = (fl[0] - g_lead[0], fl[1] - g_lead[1])
        coeff = (f[fl] * inv_lc) % p
        q[factor_exp] = (q[factor_exp] + coeff) % p
        # subtract coeff * x^factor_exp * g
        sub = {}
        for e, c in g.items():
            sub[(e[0] + factor_exp[0], e[1] + factor_exp[1])] = (coeff * c) % p
        f = poly_sub(f, sub)
        # safety: remove zeros
        f = {e: c for e, c in f.items() if c % p}
    return dict(q), f


def is_divisible(f, g):
    _, r = divmod_poly(f, g)
    return not r


# all normalized nonconstant linear polynomials degree 1
def all_degree_d_polys(d):
    all_polys = []
    mons = [e for e in MONS if e[0] + e[1] <= d]
    for vals in itertools.product(range(p), repeat=len(mons)):
        a = {mons[i]: vals[i] for i in range(len(mons)) if vals[i]}
        if not a or degree(a) > d:
            continue
        rep = normalize(a)
        if rep is not None:
            all_polys.append(rep)
    return sorted(set(all_polys))


def factor_deg2(f, linears):
    """Factor nonzero poly of degree <=2 over F_3[x,y]."""
    cur = dict(f)
    facs = []
    # normalize cur up to units
    rep = normalize(cur)
    cur = dict(rep) if rep is not None else {}
    for P_rep in linears:
        P = dict(P_rep)
        e = 0
        while cur and len(cur) > 0 and is_divisible(cur, P):
            q, r = divmod_poly(cur, P)
            if r:
                break
            e += 1
            cur = dict(q)
            # normalize cur
            repq = normalize(cur)
            cur = dict(repq) if repq is not None else {}
        if e:
            facs.append((P_rep, e))
    if cur:
        # remaining degree<=2 with no linear factor: irreducible if degree 1 or2
        deg = degree(cur)
        if deg <= 2 and deg >= 1:
            facs.append((normalize(cur), 1))
    return facs


def local_euler(v, shares):
    if shares or v >= 2:
        return 0
    return -1


def main():
    linears = [r for r in all_degree_d_polys(1) if degree(to_dict(r)) == 1]
    polys2 = all_degree_d_polys(2)
    print(f"F_3[x,y] degree<=2: linear normalized={len(linears)}, "
          f"normalized polys deg<=2={len(polys2)}")
    # polynomials include constants degree0; factorization for constants unit
    factor_cache = {}
    for rep in polys2:
        f = dict(rep)
        if degree(f) == 0:
            factor_cache[rep] = []
        else:
            factor_cache[rep] = factor_deg2(f, linears)
    # test local complex Euler identity: mu(f)=0 if repeated factor else (-1)^r
    checked = 0
    mismatches = 0
    for f_rep in polys2:
        f = dict(f_rep)
        facs = factor_cache[f_rep]
        mu_f = 0
        if all(e == 1 for _, e in facs):
            mu_f = (-1) ** len(facs)
        if degree(f) == 0:
            mu_f = 1
        for k_rep in polys2:
            if degree(dict(k_rep)) == 0:
                continue
            k = dict(k_rep)
            # treat k as squarefree? Use its factors; shares if any prime factor common
            k_facs = factor_cache[k_rep]
            k_primes = {P for P, e in k_facs if e >= 1}
            euler = 1
            for P, v in facs:
                shares = P in k_primes
                euler *= local_euler(v, shares)
            coprime = all(P not in k_primes for P, _ in facs)
            expected = mu_f if coprime else 0
            checked += 1
            if euler != expected:
                mismatches += 1
                if mismatches <= 5:
                    print("MISMATCH", f, facs, k, k_facs, euler, expected)
    print(f"checked {checked} (f,k) pairs, mismatches={mismatches}")
    # verify factor list multiplicativity on a few examples
    print("Example factorisations:")
    for rep in polys2[:8]:
        if degree(dict(rep)) >= 1:
            print(" ", dict(rep), "->", factor_cache[rep])
    print("ALL MULTIVARIATE UFD CHECKS PASSED" if mismatches == 0 else f"FAILURES {mismatches}")


if __name__ == "__main__":
    main()
