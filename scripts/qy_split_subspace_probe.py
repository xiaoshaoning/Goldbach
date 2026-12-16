#!/usr/bin/env python3
"""Split QY matrix by the persistent arithmetic subspace S.

S = {77, 91, 119, 1001, 1309, 1547, 17017} (band divisors supported by
the dominant eigenmode in qy_rank_scaling_probe).  For N=10000/20000 and
K=40..160, compute main and residual contributions:
  T3W = sum G, Qr = 1^T M 1,
  Qr_split = Qr_main + Qr_rem + 2*cross.
Report residual spectrum and signed/absolute ratio.
"""
from math import log
import numpy as np
from numeric_utils import sieve_mu_lam_spf

S = {77, 91, 119, 1001, 1309, 1547, 17017}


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
        Aabs = [abs(x) for x in A]
        maxr = N // min(a for a, _ in entries)
        m = len(entries)
        names = [a for a, _ in entries]
        main_idx = [i for i, a in enumerate(names) if a in S]
        rem_idx = [i for i, a in enumerate(names) if a not in S]
        print(f"\n=== N={N}, m={m}, maxr={maxr}, |S_idx|={len(main_idx)} ===")
        print("S-index entries:", [(names[i], entries[i][1]) for i in main_idx])
        for K in [40, 80, 160]:
            Uarr = [0.0] * (N + 1)
            Uabs = [0.0] * (N + 1)
            for n in range(2, N + 1):
                for d in divisors(n):
                    k = n // d
                    if k <= K and mu[d] != 0:
                        val = mu[d] * log(d)
                        Uarr[n] += val
                        Uabs[n] += abs(val)
            G = np.zeros((m, maxr + 1), dtype=float)
            Gabs = np.zeros((m, maxr + 1), dtype=float)
            for idx, (a, ca) in enumerate(entries):
                for r in range(1, maxr + 1):
                    n = a * r
                    if n <= N:
                        G[idx, r] = ca * A[n] * Uarr[n]
                        Gabs[idx, r] = abs(ca) * Aabs[n] * Uabs[n]
            GM = G[main_idx, :]
            GR = G[rem_idx, :]
            GRabs = Gabs[rem_idx, :]
            T3W = float(np.sum(G))
            T3WM = float(np.sum(GM))
            T3WR = float(np.sum(GR))
            gs = np.sum(GM, axis=0)
            gr = np.sum(GR, axis=0)
            Qr = float(np.sum(np.sum(G, axis=0) ** 2))
            QrM = float(np.sum(gs ** 2))
            QrR = float(np.sum(gr ** 2))
            cross = float(np.sum(gs * gr))
            # eigenvalues of residual matrix
            if len(rem_idx) >= 2:
                MR = GR @ GR.T
                eig = np.linalg.eigvalsh(MR)
                eig = np.sort(eig)[::-1]
                lam1 = eig[0] if len(eig) else 0.0
                lam2 = eig[1] if len(eig) > 1 else 0.0
                eig_frac = float(lam1 / np.sum(np.abs(eig))) if np.sum(np.abs(eig)) else 0.0
                eig_frac2 = float((eig[0] + eig[1]) / np.sum(np.abs(eig))) if np.sum(np.abs(eig)) else 0.0
            else:
                lam1 = lam2 = eig_frac = eig_frac2 = 0.0
            QrRabs = float(np.sum(np.sum(GRabs, axis=0) ** 2))
            ratio_ra = QrR / QrRabs if QrRabs else 0.0
            print(f"K={K:3d}: T3W={T3W:.3e} main={T3WM:.3e} rem={T3WR:.3e} | "
                  f"Qr={Qr:.3e} main={QrM:.3e} rem={QrR:.3e} cross={cross:.3e} | "
                  f"rem_lam1={lam1:.2e} lam2={lam2:.2e} frac1={eig_frac:.3f} frac2={eig_frac2:.3f} "
                  f"signed/abs={ratio_ra:.5f}")


if __name__ == "__main__":
    main()
