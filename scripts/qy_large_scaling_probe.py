#!/usr/bin/env python3
"""Large-N scaling of QY main/residual split.

Runs N=40000,80000 with K=80,160,320 and reports T3W/N, main T3W/N,
residual Qr/N, residual signed/abs, and residual top-mode fractions.
"""
from math import log
import numpy as np
from numeric_utils import sieve_mu_lam_spf

S = {77, 91, 119, 1001, 1309, 1547, 17017}


def main():
    for N in [40000, 80000]:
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
        Aabs = [0.0] * (N + 1)
        for n in range(2, N + 1):
            if not rough(n):
                continue
            val = 0.0; valabs = 0.0
            for d in divisors(n):
                if d <= U or not rough(d):
                    continue
                ell = n // d
                if ell <= V or not rough(ell):
                    continue
                md = mu[d]
                if md != 0:
                    t = md * cV[ell]
                    val += t; valabs += abs(t)
            A[n] = val; Aabs[n] = valabs
        maxr = N // min(a for a, _ in entries)
        names = [a for a, _ in entries]
        main_idx = [i for i, a in enumerate(names) if a in S]
        rem_idx = [i for i, a in enumerate(names) if a not in S]
        print(f"\n=== N={N}, maxr={maxr} ===")
        for K in [80, 160, 320]:
            Uarr = [0.0] * (N + 1); Uabs = [0.0] * (N + 1)
            for n in range(2, N + 1):
                for d in divisors(n):
                    k = n // d
                    if k <= K and mu[d] != 0:
                        val = mu[d] * log(d)
                        Uarr[n] += val; Uabs[n] += abs(val)
            m = len(entries)
            G = np.zeros((m, maxr + 1)); Gabs = np.zeros((m, maxr + 1))
            for idx, (a, ca) in enumerate(entries):
                for r in range(1, maxr + 1):
                    n = a * r
                    if n <= N:
                        G[idx, r] = ca * A[n] * Uarr[n]
                        Gabs[idx, r] = abs(ca) * Aabs[n] * Uabs[n]
            tot = np.sum(G, axis=0)
            T3W = float(np.sum(tot))
            T3WM = float(np.sum(G[main_idx, :]))
            GR = G[rem_idx, :]; GRabs = Gabs[rem_idx, :]
            Qr = float(np.sum(tot * tot))
            gr = np.sum(GR, axis=0)
            QrR = float(np.sum(gr * gr))
            gr_abs = np.sum(GRabs, axis=0)
            QrRabs = float(np.sum(gr_abs * gr_abs))
            if len(rem_idx) >= 2:
                MR = GR @ GR.T
                eig = np.sort(np.linalg.eigvalsh(MR))[::-1]
                e_sum = np.sum(np.abs(eig))
                f1 = float(eig[0] / e_sum) if e_sum else 0.0
                f2 = float((eig[0] + eig[1]) / e_sum) if e_sum else 0.0
            else:
                f1 = f2 = 0.0
            ratio = QrR / QrRabs if QrRabs else 0.0
            print(f"K={K:3d}: T3W/N={T3W/N:.3f} main/N={T3WM/N:.3f} "
                  f"Qr/N={Qr/N:.3e} QrRem/N={QrR/N:.3e} "
                  f"rem_s/a={ratio:.4f} frac1={f1:.3f} frac2={f2:.3f}")


if __name__ == "__main__":
    main()
