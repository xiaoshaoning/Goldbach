#!/usr/bin/env python3
"""Finite probe of the exact Cech resolution of the divisor cover.

For fixed Q, box M_D and each h in M_D, let f=Q-h and let Div_all(f) be
all monic divisors g of f (including 1 and f).  The cover sets
V_g = {h in M_D : g | Q-h} cover M_D because f=Q-h itself is in V_f.
The Cech double complex with coefficient complex F_h = reduced chains of
Delta(P_f) has groups indexed by nonempty chains of divisors g of f
containing h, and differentials preserving h.  For each fixed h the
horizontal complex is the non-augmented full simplex on the m=|Div_all(f)|
divisors of f, which has Euler characteristic 1 and homology Q in degree 0.
Therefore the total bicomplex has Euler characteristic
    sum_h chi(F_h) = sum_h mu(Q-h)=S(Q)
and total homology rank = number of squarefree Q-h; its chain dimension is
multiplied by 2^m - 1, so it is an exact Cech resolution but not a
compression.  This probe reports the expansion factors on small boxes.
Finite diagnostic only.
"""
from ff_local_complex_probe import factor_monic
import ff_gram as fg
from smallff import SmallField


def divisor_count_all(facs):
    m = 1
    for _, e in facs:
        m *= (e + 1)
    return m


def main():
    p = 3
    sf = SmallField(p, 3)
    irr = fg.monic_irreducibles(p, 3)
    print("Exact Cech resolution expansion factors on F_3[t]")
    for d in range(1, 4):
        Q = [0] * d + [1]
        for D in range(0, d + 1):
            total_factor = 0
            hom_rank = 0
            S = 0
            n = 0
            max_factor = 0
            for h in sf.polys[D]:
                f = sf.sub(Q, h)
                df = len(f) - 1
                if df < 0 or df > sf.maxdeg:
                    continue
                facs = factor_monic(f, irr, p)
                sq = all(e == 1 for _, e in facs)
                mu = sf.mu[df][sf.encode(f)]
                m = divisor_count_all(facs)
                factor = 2 ** m - 1
                total_factor += factor
                max_factor = max(max_factor, factor)
                hom_rank += (1 if sq else 0)
                S += mu
                n += 1
            print(f" Q=t^{d},D={D}: fibers={n}, S(Q)={S:3d}, "
                  f"Cech homology rank={hom_rank:2d}, "
                  f"sum chain-factor(2^m-1)={total_factor:4d}, "
                  f"max factor={max_factor:3d}")
    print("(Exact Euler/homology preservation but exponential chain expansion; "
          "cross-h mixing is still absent in this split Cech complex.)")


if __name__ == "__main__":
    main()
