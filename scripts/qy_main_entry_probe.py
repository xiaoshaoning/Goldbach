#!/usr/bin/env python3
"""Entry-by-entry decomposition of the dominant QY subspace S.

For N=10000,20000 and K=80,160, computes for each a in
S={77,91,119,1001,1309,1547,17017}:
  T_a = sum_r G[a,r],
  selfQ_a = sum_r G[a,r]^2,
and prints contributions normalized by the total T3W and Qr.
"""
from math import log
import numpy as np
from numeric_utils import sieve_mu_lam_spf

S = [77, 91, 119, 1001, 1309, 1547, 17017]


def main():
    for N in [10000, 20000]:
        h = 2; U = V = 5; Z = 3; rho = 0.5
        P1 = [5, 7]; P2 = [11, 13, 17]
        V1 = sum(1.0 / p for p in P1); V2 = sum(1.0 / p for p in P2)
        mu, lam, spf = sieve_mu_lam_spf(N + h)
        cV = [0.0] * (N + 1)
        for d in range(V + 1, N + 1):
            if lam[d]:
                for mlt in range(d, N + 1, d):
                    cV[mlt] += lam[d]
        entries = []

        def rec(idx, a, coeff, counts):
            if idx == 2:
                if all(c >= 1 for c in counts):
                    entries.append((a, coeff))
                return
            primes = P1 if idx == 0 else P2
            Vi = V1 if idx == 0 else V2
            for mask in range(1 << len(primes)):
                aa = a; cnt = 0
                for j, p in enumerate(primes):
                    if mask & (1 << j):
                        aa *= p; cnt += 1
                if cnt >= 1:
                    newc = coeff * cnt * ((rho - 1) ** (cnt - 1)) / Vi
                    rec(idx + 1, aa, newc, counts + [cnt])
        rec(0, 1, 1.0, [])

        def rough(n):
            return n == 1 or spf[n] > Z

        def divisors(n):
            ds = [1]; mm = n
            while mm > 1:
                p = spf[mm]; e = 0
                while mm % p == 0:
                    mm //= p; e += 1
                new = []; pe = 1
                for _ in range(e + 1):
                    for d in ds:
                        new.append(d * pe)
                    pe *= p
                ds = new
            return ds

        A = [0.0] * (N + 1)
        for n in range(2, N + 1):
            if not rough(n):
                continue
            val = 0.0
            for d in divisors(n):
                if d <= U or not rough(d):
                    continue
                ell = n // d
                if ell <= V or not rough(ell):
                    continue
                md = mu[d]
                if md != 0:
                    val += md * cV[ell]
            A[n] = val
        maxr = N // min(a for a, _ in entries)
        names = [a for a, _ in entries]
        print(f"\n=== N={N}, maxr={maxr} ===")
        for K in [80, 160]:
            Uarr = [0.0] * (N + 1)
            for n in range(2, N + 1):
                for d in divisors(n):
                    k = n // d
                    if k <= K and mu[d] != 0:
                        Uarr[n] += mu[d] * log(d)
            # G for all entries
            G = {}
            for a, ca in entries:
                arr = np.zeros(maxr + 1)
                for r in range(1, maxr + 1):
                    n = a * r
                    if n <= N:
                        arr[r] = ca * A[n] * Uarr[n]
                G[a] = arr
            tot = np.zeros(maxr + 1)
            for a in names:
                tot += G[a]
            Ttot = float(np.sum(tot)); Qtot = float(np.sum(tot * tot))
            print(f"K={K}: T3W={Ttot:.3e}, Qr={Qtot:.3e}")
            for a in S:
                if a not in G:
                    continue
                ga = G[a]
                Ta = float(np.sum(ga)); selfQ = float(np.sum(ga * ga))
                fracT = Ta / Ttot if Ttot else 0.0
                fracQ = selfQ / Qtot if Qtot else 0.0
                # cross with all other entries
                crossQ = float(2 * np.sum(ga * (tot - ga)))
                print(f"  a={a:5d}: T_a={Ta: .4e} ({fracT: .4f} of T), "
                      f"selfQ={selfQ:.3e} ({fracQ:.4f} Q), crossQ={crossQ: .3e}")


if __name__ == "__main__":
    main()
