#!/usr/bin/env python3
"""Finite probe of slice-chain Betti/compression counts.

For small F_3[t], F_5[t], Q of degree d and boxes h in M_D:
- C(Q) = direct sum_h reduced chain complex of Delta(P_{Q-h});
- homology rank = number of squarefree f=Q-h;
- Euler trace = sum_h mu(Q-h);
- total chain dimension = sum of strict divisor-chain counts.
Also computes the coprime-restricted local complex C^cop(Q;k):
- total chain dimension = sum_h 2^{# bad prime factors of Q-h};
- homology rank = #{h : Q-h squarefree and (Q-h,k)=1};
- Euler trace = restricted Möbius sum.

Finite diagnostic only; tests Betti/compression growth and Euler
cancellation ratios.
"""
import ff_gram as fg
from smallff import SmallField
from ff_local_complex_probe import factor_monic


def divisor_chain_count(facs):
    """Number of nonempty strict chains in the open proper-divisor poset.
    facs is a list of (P, exponent)."""
    # Generate divisors as exponent tuples, excluding all-zero and top.
    exps = [e for _, e in facs]
    if not exps:
        return 0
    import itertools
    tuples = list(itertools.product(*[range(e + 1) for e in exps]))
    top = tuple(exps)
    zero = tuple(0 for _ in exps)
    proper = [t for t in tuples if t != top and t != zero]
    # sort by total degree/tuple sum
    proper.sort(key=sum)
    # DP: number of chains ending at t
    end = {}
    total = 0
    for t in proper:
        c = 1
        for u in proper:
            if sum(u) >= sum(t):
                break
            if all(u[i] <= t[i] for i in range(len(t))):
                c += end[u]
        end[t] = c
        total += c
    return total


def analysis_field(p, maxdeg, maxD):
    sf = SmallField(p, maxdeg)
    irr = fg.monic_irreducibles(p, maxdeg)
    # cache factorization/mu/chain count for monic polynomials degree <= maxdeg
    cache = {}
    for d in range(maxdeg + 1):
        for idx, f in enumerate(sf.polys[d]):
            facs = factor_monic(f, irr, p)
            sq = all(e == 1 for _, e in facs)
            mu = sf.mu[d][idx]
            cc = divisor_chain_count(facs)
            cache[(d, idx)] = (facs, sq, mu, cc)
    print(f"\n=== F_{p}[t], maxdeg={maxdeg}, D<= {maxD} ===")
    for D in range(maxD + 1):
        # sample all Q if modest; else sample fixed patterns
        if p ** maxdeg <= 300:
            Qs = [(d, idx, f) for d in range(maxdeg + 1)
                  for idx, f in enumerate(sf.polys[d])]
        else:
            Qs = [(maxdeg, idx, f) for idx, f in enumerate(sf.polys[maxdeg])]
        sums = []
        for d, qi, Q in Qs:
            if D > d:
                continue
            for hi, h in enumerate(sf.polys[D]):
                f = sf.sub(Q, h)
                df = len(f) - 1
                if df < 0:
                    continue
                sf_idx = sf.encode(f)
                if df > maxdeg:
                    continue
                facs, sq, mu, cc = cache[(df, sf_idx)]
                hom_rank = 1 if sq and len(facs) > 0 else (1 if sq else 0)
                # reduced Δ(P_f): squarefree with omega>=1 has one reduced class
                # (omega=1 has H_{-1}=Q); nonsquarefree 0
                euler = mu
                sums.append((cc, hom_rank, euler))
        if not sums:
            continue
        avg_cc = sum(x[0] for x in sums) / len(sums)
        avg_h = sum(x[1] for x in sums) / len(sums)
        # signed cancellation ratio: |sum euler| / sum |euler|
        s_signed = abs(sum(x[2] for x in sums))
        s_abs = sum(abs(x[2]) for x in sums)
        cancel = s_signed / s_abs if s_abs else 0
        chain_over_hom = avg_cc / avg_h if avg_h else 0
        print(f" D={D}: slices={len(sums):5d} "
              f"avg_chaindim={avg_cc:8.2f} avg_homrank={avg_h:5.2f} "
              f"chain/hom={chain_over_hom:8.2f} "
              f"|Euler|/abs={cancel:.3f}")
    # coprime local complex summary on Q=t^d, k of degree<=2
    print(" Coprime local complex C^cop(Q;k) summary:")
    tot_rows = 0
    sum_dim = 0
    sum_hom = 0
    sum_abs_e = 0
    max_dim = 0
    max_ratio = 0.0
    for d in range(1, maxdeg + 1):
        Q = sf.polys[d][0]  # Q=t^d
        for D in range(0, min(maxD, d) + 1):
            for dk in range(0, min(2, maxdeg) + 1):
                for ik, k in enumerate(sf.polys[dk]):
                    if sf.mu[dk][ik] == 0:
                        continue
                    tot_dim = hom = eul = 0
                    k_primes = {tuple(P) for P, e in factor_monic(k, irr, p)}
                    for h in sf.polys[D]:
                        f = sf.sub(Q, h)
                        df = len(f) - 1
                        if df < 0 or df > maxdeg:
                            continue
                        facs, sq, mu, cc = cache[(df, sf.encode(f))]
                        bad = sum(1 for P, v in facs if v >= 2 or tuple(P) in k_primes)
                        tot_dim += 2 ** bad
                        if sq and all(tuple(P) not in k_primes for P, _ in facs):
                            hom += 1
                            eul += mu
                    tot_rows += 1
                    sum_dim += tot_dim
                    sum_hom += hom
                    sum_abs_e += abs(eul)
                    max_dim = max(max_dim, tot_dim)
                    if hom:
                        max_ratio = max(max_ratio, tot_dim / hom)
    print(f"  rows={tot_rows}, avg_chaindim={sum_dim/max(tot_rows,1):.2f}, "
          f"avg_homrank={sum_hom/max(tot_rows,1):.2f}, "
          f"max_chaindim={max_dim}, max_chain/hom={max_ratio:.2f}, "
          f"avg_|Euler|={sum_abs_e/max(tot_rows,1):.2f}")


def main():
    analysis_field(3, 4, 2)
    analysis_field(5, 3, 2)


if __name__ == "__main__":
    main()
