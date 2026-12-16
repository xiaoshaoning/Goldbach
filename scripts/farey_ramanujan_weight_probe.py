#!/usr/bin/env python3
"""Ramanujan weight statistics for the Farey error.

Computes w_Q(h)=sum_{q=2..Q} c_q(h) for h=1..Y at Y=20000,Q=161:
max, rms, mean of |w_Q(h)|.  Used to check whether averaged-Chowla
absolute bounds can control Err=sum_h w_Q(h) C(h).
"""
import math
from math import gcd


def main():
    Y, Q = 20000, 161
    spf = list(range(Q + 1))
    for i in range(2, Q + 1):
        if spf[i] == i:
            for k in range(i, Q + 1, i):
                if spf[k] == k:
                    spf[k] = i

    def mob(n):
        c = 0
        m = n
        while m > 1:
            p = spf[m]; m //= p
            if m % p == 0:
                return 0
            c += 1
        return -1 if c % 2 else 1

    phi = list(range(Q + 1))
    for p in range(2, Q + 1):
        if spf[p] == p:
            for k in range(p, Q + 1, p):
                phi[k] -= phi[k] // p

    def cq(q, h):
        g = gcd(q, h)
        m = q // g
        mu_m = mob(m)
        if mu_m == 0:
            return 0
        return mu_m * phi[q] // phi[m]

    vals = []
    mx = mh = 0
    for h in range(1, Y + 1):
        w = 0
        for q in range(2, Q + 1):
            w += cq(q, h)
        aw = abs(w)
        vals.append(aw)
        if aw > mx:
            mx, mh = aw, h
    rms = math.sqrt(sum(x * x for x in vals) / len(vals))
    mean = sum(vals) / len(vals)
    print(f"Y={Y}, Q={Q}: max|w|={mx} at h={mh}, rms={rms:.2f}, mean={mean:.2f}")
    print(f"max/Y={mx/Y:.5f}, rms/Y={rms/Y:.5f}, max/Q={mx/Q:.3f}")
    print("RAMANUJAN WEIGHT PROBE COMPLETED")


if __name__ == "__main__":
    main()
