#!/usr/bin/env python3
"""Compute sign-isotypic rational cohomology of the full braid complement.

For ordered configuration space Conf_n(C) (braid arrangement complement),
H^*(Conf_n;Q) is the Orlik-Solomon algebra of the braid arrangement; the
unordered configuration space UConf_n = Conf_n/S_n, and the rank-one local
system L_sign corresponds to the sign-isotypic part of H^*(Conf_n;Q).

This script builds the Orlik-Solomon algebra for n<=5, verifies its Hilbert
series prod_{k=1}^{n-1}(1+k t), and computes the graded trace average
    b_d^sign = (1/n!) sum_{sigma in S_n} sign(sigma) Tr(sigma | H^d).
Finite diagnostic/check; no proof of subexponential growth.
"""
from fractions import Fraction
import itertools
import sympy as sp


def exterior_product(mask1, mask2, m):
    """Multiply two exterior monomials (bitmasks over m generators)."""
    if mask1 & mask2:
        return None
    # count inversions between set bits for wedge sign
    bits1 = [i for i in range(m) if (mask1 >> i) & 1]
    bits2 = [i for i in range(m) if (mask2 >> i) & 1]
    inv = 0
    for a in bits1:
        for b in bits2:
            if a > b:
                inv += 1
    mask = mask1 | mask2
    return mask, (-1 if inv % 2 else 1)


def build_os(n):
    pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
    m = len(pairs)
    idx = {p: k for k, p in enumerate(pairs)}
    # Arnold relation for each triple i<j<k:
    # e_ij^e_jk - e_ij^e_ik + e_ik^e_jk? Use standard circuit relation
    rels2 = []
    for i in range(n):
        for j in range(i + 1, n):
            for k in range(j + 1, n):
                a = 1 << idx[(i, j)]
                b = 1 << idx[(i, k)]
                c = 1 << idx[(j, k)]
                # Arnold/Orlik-Solomon relation:
                # e_ij∧e_jk + e_jk∧e_ki + e_ki∧e_ij = 0,
                # with e_ki=e_ik, giving a∧c - b∧c - a∧b = 0.
                rel = {}
                for x, y, coef in [(a, c, 1), (b, c, -1), (a, b, -1)]:
                    prod = exterior_product(x, y, m)
                    if prod is None:
                        continue
                    mask, s = prod
                    rel[mask] = rel.get(mask, 0) + coef * s
                rels2.append(rel)
    # For each degree d, generate all multiples of relations by exterior monomials
    basis_by_deg = {d: None for d in range(m + 1)}
    proj_by_deg = {d: None for d in range(m + 1)}
    for d in range(m + 1):
        masks = [mask for mask in range(1 << m) if bin(mask).count('1') == d]
        if d < 2 or not rels2:
            basis_by_deg[d] = None
            proj_by_deg[d] = None
            continue
        # build lifted relation rows in coordinates masks
        rows = []
        for rel in rels2:
            # multiply rel by every monomial of degree d-2 disjoint from support
            # enumerate monomials of degree d-2
            for mono in range(1 << m):
                if bin(mono).count('1') != d - 2:
                    continue
                # do not skip overlapping monomials: wedge product handles zeros
                vec = [Fraction(0)] * len(masks)
                for rm, coef in rel.items():
                    prod = exterior_product(mono, rm, m)
                    if prod is None:
                        continue
                    mask, s = prod
                    vec[masks.index(mask)] += Fraction(coef * s)
                if any(vec):
                    rows.append(vec)
        # skip if no relations
        if not rows:
            continue
        M = sp.Matrix([[sp.Rational(x.numerator, x.denominator) for x in r]
                       for r in rows])
        rref, pivcols = M.rref()
        pivcols = list(pivcols)
        nonpiv = [j for j in range(len(masks)) if j not in pivcols]
        basis_by_deg[d] = [masks[j] for j in nonpiv]
        # store rref and nonpiv for reduction
        proj_by_deg[d] = (rref, pivcols, nonpiv, masks)
    return pairs, m, basis_by_deg, proj_by_deg


def perm_apply_monomial(mask, pairs, perm, m):
    """Apply permutation perm (tuple) to exterior monomial mask with signs."""
    bits = [i for i in range(m) if (mask >> i) & 1]
    # map generators: pairs (i,j) -> sorted icons; orientation signs
    perm_sign = 0
    out_mask = 0
    # generate list of mapped generator indices plus orientation signs
    mapped = []
    for bi in bits:
        i, j = pairs[bi]
        a, b = perm[i], perm[j]
        if a == b:
            return None
        # Orlik-Solomon generators are indexed by unordered hyperplanes {i,j};
        # e_{ji}=e_{ij} (no orientation sign from swapping indices).
        if a > b:
            a, b = b, a
        mapped.append((a, b))
    # wedge reordering sign relative to original generator order
    # map bit indices and sort according to bit index
    ids = []
    for p in mapped:
        # find index in pairs (same order as pair list)
        ids.append(pairs.index(p))
    # calculate sign to sort ids ascending from original mapped order
    inv = 0
    for x in range(len(ids)):
        for y in range(x + 1, len(ids)):
            if ids[x] > ids[y]:
                inv += 1
    sign = -1 if ((perm_sign + inv) % 2) else 1
    for id_ in ids:
        out_mask |= (1 << id_)
    return out_mask, sign


def quotient_coords(mask, sign, proj):
    """Coordinates in quotient basis after reducing modulo relation rowspace."""
    if proj is None:
        return None
    rref, pivcols, nonpiv, masks = proj
    # vector in full degree basis
    vec = [sp.Integer(0)] * len(masks)
    vec[masks.index(mask)] = sp.Integer(sign)
    # reduce pivot columns using rref rows: rref row pivot has1 at piv, other coeffs
    # For each pivot col, subtract vec[piv]*row to zero pivot (process all piv)
    for row_idx, pc in enumerate(pivcols):
        c = vec[pc]
        if c != 0:
            for j in range(len(masks)):
                if rref[row_idx, j] != 0:
                    vec[j] -= c * rref[row_idx, j]
    # after reduction all pivot entries zero; quotient coordinates nonpiv
    return [vec[j] for j in nonpiv]


def main():
    for n in range(2, 6):
        pairs, m, basis, proj = build_os(n)
        # expected dimensions by Orlik-Solomon braid arrangement:
        # prod_{k=1}^{n-1}(1+k t)
        exp_poly = [1]
        for k in range(1, n):
            new = [0] * (len(exp_poly) + 1)
            for i, c in enumerate(exp_poly):
                new[i] += c
                new[i + 1] += c * k
            exp_poly = new
        dims = []
        for d in range(m + 1):
            if basis[d] is None:
                # no relations degree<2 or maybe degree d; exterior dim choose(m,d)
                dims.append(len([1 for mask in range(1 << m)
                                 if bin(mask).count('1') == d]))
            else:
                dims.append(len(basis[d]))
        print(f"\n=== n={n}, OS dims={dims}, expected={exp_poly} ===")
        # sign-isotypic Betti via character average over S_n
        perms = list(itertools.permutations(range(n)))
        # sign of permutation
        def perm_sign(perm):
            inv = 0
            for i in range(n):
                for j in range(i + 1, n):
                    if perm[i] > perm[j]:
                        inv += 1
            return -1 if inv % 2 else 1
        sign_betti = [0] * (m + 1)
        for perm in perms:
            ps = perm_sign(perm)
            for d in range(m + 1):
                bd = basis[d]
                if bd is None:
                    # full exterior degree no relations: trace of permutation on wedge basis
                    # compute directly over all masks degree d
                    masks = [mask for mask in range(1 << m)
                             if bin(mask).count('1') == d]
                    tr = 0
                    for mask in masks:
                        res = perm_apply_monomial(mask, pairs, perm, m)
                        if res is None:
                            continue
                        outmask, s = res
                        if outmask == mask:
                            tr += s
                    sign_betti[d] += ps * tr
                else:
                    # action on quotient basis
                    proj_d = proj[d]
                    nonpiv_masks = bd
                    trace = 0
                    # For each basis mask, apply perm, reduce, read diagonal coordinate
                    for col, mask in enumerate(nonpiv_masks):
                        res = perm_apply_monomial(mask, pairs, perm, m)
                        if res is None:
                            continue
                        outmask, s = res
                        if outmask not in proj_d[3]:
                            continue
                        coords = quotient_coords(outmask, s, proj_d)
                        if coords is None:
                            continue
                        trace += coords[col]
                    sign_betti[d] += ps * trace
        # divide by n!
        import math
        sign_betti = [sp.Rational(x, math.factorial(n)) for x in sign_betti]
        print(" sign-isotypic Betti dims:", sign_betti)
        print(" total sign Betti sum:", sum(sign_betti))


if __name__ == "__main__":
    main()
