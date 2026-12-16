#!/usr/bin/env python3
"""Scaling of the dominant eigenmodes of the QY matrix M=GG^T.

Runs the finite QY model at N=10000,20000 and K=40,80,160,320,
reporting top eigenvalues, Qr fractions, T3W projections, and top-mode
support (indices with |v|>0.1).
"""
from math import log
import numpy as np
from numeric_utils import sieve_mu_lam_spf


def build_entries(N):
    h = 2; V = 5; rho = 0.5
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
    return entries, mu, lam, spf, cV


def main():
    for N in [10000, 20000]:
        entries, mu, lam, spf, cV = build_entries(N)
        U = V = 5; Z = 3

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
        m = len(entries)
        print(f"\n=== N={N}, m={m}, maxr={maxr} ===")
        for K in [40, 80, 160, 320]:
            Uarr = [0.0] * (N + 1)
            for n in range(2, N + 1):
                for d in divisors(n):
                    k = n // d
                    if k <= K and mu[d] != 0:
                        Uarr[n] += mu[d] * log(d)
            G = np.zeros((m, maxr + 1), dtype=float)
            for idx, (a, ca) in enumerate(entries):
                for r in range(1, maxr + 1):
                    n = a * r
                    if n <= N:
                        G[idx, r] = ca * A[n] * Uarr[n]
            M = G @ G.T
            eigvals, eigvecs = np.linalg.eigh(M)
            order = np.argsort(eigvals)[::-1]
            eigvals = eigvals[order]; eigvecs = eigvecs[:, order]
            ones = np.ones(m)
            Qr = float(ones @ M @ ones)
            T3W = float(np.sum(G))
            g1 = G @ np.ones(maxr + 1)
            fracs = []
            support = []
            for j in range(min(3, m)):
                v = eigvecs[:, j]; lamj = max(eigvals[j], 0.0)
                fracs.append(lamj * (ones @ v) ** 2 / Qr if Qr else 0.0)
                inds = [i for i in range(m) if abs(v[i]) > 0.1]
                support.append(tuple(int(entries[i][0]) for i in inds[:6]))
            top1 = eigvecs[:, 0]; top2 = eigvecs[:, 1]
            p1 = (ones @ top1) * (top1 @ g1)
            p2 = (ones @ top2) * (top2 @ g1)
            print(f"K={K:3d}: Qr={Qr:.3e} T3W={T3W:.3e} "
                  f"lam1/2/3=({eigvals[0]:.2e},{eigvals[1]:.2e},{eigvals[2]:.2e}) "
                  f"frac1/2/3=({fracs[0]:.3f},{fracs[1]:.3f},{fracs[2]:.3f}) "
                  f"top_proj=({p1:.2e},{p2:.2e}) sup1={support[0]} sup2={support[1]}")


if __name__ == "__main__":
    main()
