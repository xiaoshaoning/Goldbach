#!/usr/bin/env python3
"""Finite zero-gap/repulsion diagnostic for Dirichlet L zeros mod q.

For q=5,7,11 and Tmax=30, finds zeros on critical line (numerically)
for all characters and reports per character min gap, mean gap, and
comparison with 2*pi/log(q*T).  Diagnostic for the zero-repulsion input
needed by Montgomery-Vaughan/Gallagher maximal bounds.
"""
import math
from ac2_complex_char_probe import char_table, find_zeros_strip


def main():
    Tmax = 30.0
    print("q   k  #zeros  min_gap  mean_gap  2pi/log(qT)")
    for q in [5, 7, 11]:
        chars = [char_table(q, k) for k in range(q - 1)]
        for k, chi in enumerate(chars):
            zs = find_zeros_strip(chi, Tmax)
            if len(zs) >= 2:
                gaps = [zs[i + 1] - zs[i] for i in range(len(zs) - 1)]
                ming = min(gaps); meang = sum(gaps) / len(gaps)
            else:
                ming = meang = float('nan')
            scale = 2 * math.pi / math.log(max(q * Tmax, 3.0))
            print(f"{q:2d} {k:3d}  {len(zs):6d}  {ming:7.3f}  {meang:8.3f}  {scale:10.3f}")
    print("AC2 ZERO REPULSION PROBE COMPLETED (finite diagnostic only)")


if __name__ == "__main__":
    main()
