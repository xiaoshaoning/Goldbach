"""Finite check of the Mobius incidence/order-complex homology.

For monic f over F_p, take the order complex of the open divisor interval
{g : 1 < g < f, g | f}.  Its reduced Euler characteristic equals mu(f).
Verifies the Euler identity and computes Betti numbers for small f.
Also counts the total naive homology rank over a small h-box.
"""
import itertools
import sys

import sympy as sp

sys.path.insert(0, '.')
import ff_gram as fg
from smallff import SmallField


def divisors_open(field, f):
    d = len(f) - 1
    out = []
    for j in range(1, d):  # nonconstant, non-equal degree
        for g in field.polys[j]:
            if fg.pmod(f, g, field.p) == [0]:
                out.append(tuple(g))
    return out


def divides(a, b, p):
    # both tuples coeff lists; a divides b
    return fg.pmod(list(b), list(a), p) == [0]


def order_complex_betti(divs, p):
    """Betti numbers of order complex of a finite poset divs (tuples)."""
    if not divs:
        return [], -1.0  # empty complex reduced Euler -1
    n = len(divs)
    # chains of length k+1 (k-simplices): strictly increasing sequences
    chains_by_dim = []
    for k in range(0, n + 1):
        chains = []
        for comb in itertools.combinations(range(n), k + 1):
            ok = True
            for a, b in zip(comb, comb[1:]):
                if not divides(divs[a], divs[b], p):
                    ok = False
                    break
            if ok:
                chains.append(comb)
        if not chains:
            break
        chains_by_dim.append(chains)
    boundary_ranks = []
    # boundary from k to k-1
    for k in range(1, len(chains_by_dim)):
        rows = chains_by_dim[k - 1]
        cols = chains_by_dim[k]
        idx = {c: i for i, c in enumerate(rows)}
        M = sp.zeros(len(rows), len(cols))
        for j, ch in enumerate(cols):
            for pos in range(len(ch)):
                face = ch[:pos] + ch[pos + 1:]
                if face in idx:
                    M[idx[face], j] += (-1) ** pos
        boundary_ranks.append(int(M.rank()))
    # Betti k = dim C_k - rank ∂_k - rank ∂_{k+1}
    betti = []
    for k in range(len(chains_by_dim)):
        dimC = len(chains_by_dim[k])
        rk_in = boundary_ranks[k - 1] if k > 0 else 0
        rk_out = boundary_ranks[k] if k < len(boundary_ranks) else 0
        betti.append(dimC - rk_in - rk_out)
    # unreduced Euler = sum (-1)^k dim C_k, reduced = unreduced - 1
    euler = sum(((-1) ** k) * len(c) for k, c in enumerate(chains_by_dim))
    return betti, float(euler - 1)


def main():
    print("Order-complex homology of open divisor intervals:")
    for p, dmax in [(3, 5), (5, 3)]:
        field = SmallField(p, dmax)
        checked = 0
        bad = 0
        examples = []
        for d in range(1, dmax + 1):
            for f in field.polys[d]:
                mu = field.mu[d][field.encode(f)]
                divs = divisors_open(field, f)
                # for prime (divs empty), reduced Euler is -1 = mu(prime)
                betti, reuler = order_complex_betti(divs, p)
                if int(round(reuler)) != mu:
                    bad += 1
                checked += 1
                if d >= 2 and len(examples) < 8:
                    examples.append((p, d, f, mu, reuler, betti))
        print(f"  p={p} d<={dmax}: checked={checked} Euler-mismatches={bad}")
        for ex in examples[:4]:
            print("    example", ex)

    # naive homology rank over a small h-box: sum of Betti numbers
    print("\nNaive total Betti rank over h-boxes (non-squarefree may cancel):")
    p = 3
    field = SmallField(p, 5)
    for d, D in [(4, 2), (5, 2)]:
        Q = [0] * d + [1]
        total_betti = 0
        total_mu = 0
        count = 0
        for h in field.polys[D]:
            f = field.sub(Q, h)
            mu = field.mu[d][field.encode(f)]
            divs = divisors_open(field, f)
            betti, reuler = order_complex_betti(divs, p)
            total_betti += sum(betti) if betti else 1  # empty complex reduced class
            total_mu += mu
            count += 1
        print(f"  p={p} d={d} D={D} #h={count} sum_mu={total_mu} "
              f"total_betti_rank={total_betti}")


if __name__ == "__main__":
    main()
