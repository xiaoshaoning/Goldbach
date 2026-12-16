#!/usr/bin/env python3
"""Probe whether T3W cancellation occurs within k or across k.

Uses t3w_scaling_probe.build_arrays.  Computes per-k signed contribution
t_k and absolute value sum a_k, then cumulative sum_k t_k versus
sum_k a_k and versus sum_k |t_k|.
Finite diagnostic only.
"""
import sys
from math import log
sys.path.insert(0, "scripts")
import t3w_scaling_probe as t3


def main():
    N = 6000
    h = 2
    Kmax = 160
    mu, A, W = t3.build_arrays(N, h)
    contributions = []
    per_abs = []
    for k in range(1, Kmax + 1):
        s = 0.0
        sa = 0.0
        maxm = (N + h) // k
        for m in range(1, maxm + 1):
            n = k * m - h
            if n < 2 or n > N or mu[m] == 0 or A[n] == 0.0 or W[n] == 0.0:
                continue
            val = mu[m] * log(m) * A[n] * W[n]
            s += val
            sa += abs(val)
        contributions.append(s)
        per_abs.append(sa)
    print(f"N={N}, h={h}, Kmax={Kmax}")
    print("K     sum_t_k       sum|t_k|      sum_a_k       sum_t/sum|t|   sum_t/sum_a")
    for K in (10, 20, 40, 80, 120, 160):
        st = sum(contributions[:K])
        sat = sum(abs(x) for x in contributions[:K])
        sa = sum(per_abs[:K])
        print(f"{K:4d} {st:12.4f} {sat:12.4f} {sa:12.4f} "
              f"{st/sat if sat else 0:12.4f} {st/sa if sa else 0:12.4f}")


if __name__ == "__main__":
    main()
