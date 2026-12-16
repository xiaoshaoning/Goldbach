#!/usr/bin/env python3
"""Finite probe for the q=1/a=1 pair-correlation functional.

Uses mpmath.zetazero to get the first zeros gamma_j of zeta and computes
the Lorentzian pair sum
    F(T) = sum_{|gamma_i|<=T, |gamma_j|<=T} 4/(4 + (gamma_i-gamma_j)^2)
(the x=1, e^{-2|v|} kernel version of KLM F_q(x,T;a)).
Reports F(T)/T and normalized ratios for several cutoffs.
Finite diagnostic only; no proof of AC2/max_a.
"""
import mpmath as mp


def main():
    mp.mp.dps = 20
    nzeros = 250
    zeros = []
    for k in range(1, nzeros + 1):
        z = mp.zetazero(k)
        zeros.append(float(z.imag))
    zeros = sorted(abs(x) for x in zeros)
    print(f"got {len(zeros)} zeta zero ordinates; first={zeros[0]:.3f}, "
          f"last={zeros[-1]:.3f}")
    print("Tcut     N(T)    F(T)          F(T)/T       F(T)/(N(T)*logT?)")
    import math
    for T in (20.0, 40.0, 80.0, 120.0, 160.0, 200.0):
        gs = [g for g in zeros if g <= T]
        s = 0.0
        for i in range(len(gs)):
            for j in range(i + 1, len(gs)):
                d = gs[i] - gs[j]
                w = 4.0 / (4.0 + d * d)
                s += 2.0 * w
            s += 1.0  # diagonal i=j weight=1
        # trivial main diagonal size N; KLM target F ~ N * T? q=1; print ratios
        denom = len(gs) * math.log(T) if T > 1 else 1.0
        print(f"{T:6.1f} {len(gs):7d} {s:13.4f} {s/T:12.4f} "
              f"{s/denom if denom else 0:12.4f}")
    print("(finite q=1 diagnostic only; AC2 requires average over moduli/max_a)")


if __name__ == "__main__":
    main()
