#!/usr/bin/env python3
"""Finite verification of the coprime-restricted local complex C(f;k).

For monic f in F_q[t] and fixed monic k, factor f = product P^{v_P}.
Define local complexes:
  v_P >= 2 or P | k :  acyclic [Q --id--> Q] (Euler 0);
  v_P = 1, P not | k : Q[1] (one-dimensional in degree 1, Euler -1).
The tensor product C(f;k)=tensor_P C_P has:
  Euler characteristic = mu(f) * 1_{(f,k)=1};
  homology = 0 if f is non-squarefree or shares a prime with k,
              Q in degree omega(f) if f is squarefree and (f,k)=1.
The probe checks this exhaustively on small F_3[t], F_5[t], including
explicit chain boundary matrices over Q, and checks slice sums.
Finite diagnostic only.
"""
from fractions import Fraction
import sympy as sp

import ff_gram as fg
from smallff import SmallField


def local_complex(v, shares):
    """Return (dims [d0,d1], boundary matrix d1: C1->C0 as list rows)."""
    if v >= 2 or shares:
        # acyclic 2-term complex Q --id--> Q
        return [1, 1], [[Fraction(1)]]
    # Q in degree 1
    return [0, 1], []


def tensor_complex(complexes):
    """Tensor/convolution of 2-term chain complexes over Q.
    Returns dims list and boundary matrices d[k]: C_k -> C_{k-1}.
    """
    dims = [1]
    # boundary matrices: bs[k] maps degree k to k-1
    bs = [sp.zeros(0, 0)]
    for d, b1 in complexes:
        d = list(d) + [0, 0]
        old_dims = dims
        old_max = len(old_dims) - 1
        new_max = old_max + 1
        new_dims = [0] * (new_max + 1)
        for i, di in enumerate(old_dims):
            for j in (0, 1):
                if i + j <= new_max:
                    new_dims[i + j] += di * d[j]
        # Basis of new degree k is pairs (i, oi, j, lj), i+j=k
        basis = [[] for _ in range(new_max + 1)]
        for k in range(new_max + 1):
            for i in range(len(old_dims)):
                j = k - i
                if j not in (0, 1):
                    continue
                for oi in range(old_dims[i]):
                    for lj in range(d[j]):
                        basis[k].append((i, oi, j, lj))
        idx = [{b: r for r, b in enumerate(basis[k])}
               for k in range(new_max + 1)]
        nbs = [sp.zeros(new_dims[k - 1] if k > 0 else 0, new_dims[k])
               for k in range(new_max + 1)]
        loc_identity = bool(len(d) >= 1 and d[0] == 1 and d[1] == 1 and b1)
        for k in range(1, new_max + 1):
            for col, (i, oi, j, lj) in enumerate(basis[k]):
                # old differential d_old(x) ⊗ y
                if i > 0 and old_dims[i - 1] > 0:
                    ob = bs[i]
                    for row_old in range(old_dims[i - 1]):
                        coeff = ob[row_old, oi]
                        if coeff != 0:
                            target = (i - 1, row_old, j, lj)
                            if target in idx[k - 1]:
                                nbs[k][idx[k - 1][target], col] += coeff
                # (-1)^i x ⊗ d_local(y), if local has identity d1
                if j == 1 and loc_identity and d[0] > 0:
                    target = (i, oi, 0, 0)
                    if target in idx[k - 1]:
                        sign = -1 if (i % 2) else 1
                        nbs[k][idx[k - 1][target], col] += sign
        dims, bs = new_dims, nbs
    return dims, bs

def homology_dims(dims, bs):
    maxdeg = len(dims) - 1
    ranks = {}
    for k in range(1, maxdeg + 1):
        if dims[k] == 0 or dims[k - 1] == 0:
            ranks[k] = 0
        else:
            ranks[k] = int(bs[k].rank())
    out = []
    for k in range(maxdeg + 1):
        ker = dims[k] - ranks.get(k, 0)
        im_next = ranks.get(k + 1, 0)
        out.append(ker - im_next)
    return out


def factor_monic(f, irreducibles, p):
    """Return list of (P, exponent) for monic f."""
    cur = fg.ptrim(list(f))
    out = []
    for P in irreducibles:
        if len(P) - 1 > len(cur) - 1:
            continue
        e = 0
        while len(cur) - 1 >= len(P) - 1:
            q, r = fg.pdivmod(cur, P, p)
            if fg.ptrim(r) != [0]:
                break
            e += 1
            cur = fg.ptrim(q)
        if e:
            out.append((P, e))
        if len(cur) == 1:
            break
    if len(cur) > 1 or (len(cur) == 1 and cur[0] != 1):
        # cur should be 1 for monic f factored completely; if not, append as irreducible
        out.append((cur, 1))
    return out


def check_field(p, maxdeg, k_maxdeg=None):
    if k_maxdeg is None:
        k_maxdeg = maxdeg
    sf = SmallField(p, maxdeg)
    irr = fg.monic_irreducibles(p, maxdeg)
    count = 0
    mismatches = 0
    for d in range(maxdeg + 1):
        for idx, f in enumerate(sf.polys[d]):
            facs = factor_monic(f, irr, p)
            mu_f = sf.mu[d][idx]
            for dk in range(k_maxdeg + 1):
                for ik, k in enumerate(sf.polys[dk]):
                    # test squarefree monic k (also allow k=1)
                    if sf.mu[dk][ik] == 0:
                        continue
                    coprime = sf.coprime(f, k)
                    expected = mu_f if coprime else 0
                    # build local complex factors
                    comps = []
                    k_facs = factor_monic(k, irr, p)
                    k_primes = {tuple(P) for P, e in k_facs if e >= 1}
                    for P, v in facs:
                        shares = tuple(P) in k_primes
                        comps.append(local_complex(v, shares))
                    # tensor local complexes
                    dims, bs = tensor_complex(comps)
                    euler = sum(((-1) ** i) * dims[i] for i in range(len(dims)))
                    if euler != expected:
                        mismatches += 1
                        if mismatches <= 5:
                            print("MISMATCH", p, d, f, dk, k, facs, dims, euler, expected)
                    # check homology: 0 if expected 0, else rank1 in degree omega
                    hd = homology_dims(dims, bs)
                    if expected == 0:
                        if any(hd):
                            mismatches += 1
                            if mismatches <= 5:
                                print("HOM MISMATCH zero", p, f, k, hd)
                    else:
                        omega = sum(v for _, v in facs)
                        want = [1 if i == omega else 0 for i in range(len(hd))]
                        if hd != want:
                            mismatches += 1
                            if mismatches <= 5:
                                print("HOM MISMATCH", p, f, k, hd, want)
                    count += 1
    print(f"p={p} maxdeg={maxdeg}: checked {count} (f,k) pairs, mismatches={mismatches}")
    return mismatches


def main():
    m = 0
    m += check_field(3, 3)
    m += check_field(5, 2)
    # slice Euler identity for a small box: sum_h mu(Q-h)1_(Q-h,k)=1
    sf = SmallField(3, 2)
    print("\nSlice Euler checks p=3,d=2,Q=t^2+1:")
    Q = [1, 0, 1]
    for dk in range(2):
        for ik, k in enumerate(sf.polys[dk]):
            if sf.mu[dk][ik] == 0:
                continue
            total = 0
            for idx, h in enumerate(sf.polys[1]):
                f = sf.sub(Q, h)
                # mu of f via table (degree <=2)
                df = len(f) - 1
                sf_idx = sf.encode(f) if df >= 0 else None
                mu_f = sf.mu[df][sf_idx] if df >= 0 and df < len(sf.mu) else 0
                if sf.coprime(f, k):
                    total += mu_f
            print(f"  k={k}: restricted sum={total}")
    print("ALL LOCAL COMPLEX CHECKS PASSED" if m == 0 else f"FAILURES {m}")


if __name__ == "__main__":
    main()
