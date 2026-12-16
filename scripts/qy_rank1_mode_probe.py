#!/usr/bin/env python3
"""Analyze the dominant eigenvalue/eigenvector of the QY matrix M=GG^T.

Reuses the finite model from qy_matrix_operator_probe:
  G[a,r] = c_a A(a r) U_K(a r + h)
  M = G G^T
and decomposes Qr = 1^T M 1 and T3W = 1^T G 1_r into eigenmodes.
Checks whether the dominant mode is proportional to c_a or another simple
vector.  Finite diagnostic only.
"""
from math import log
import numpy as np
from numeric_utils import sieve_mu_lam_spf


def main():
    N = 5000
    h = 2
    U = V = 5
    Z = 3
    rho = 0.5
    P1 = [5, 7]
    P2 = [11, 13, 17]
    V1 = sum(1.0 / p for p in P1)
    V2 = sum(1.0 / p for p in P2)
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
            aa = a
            cnt = 0
            for j, p in enumerate(primes):
                if mask & (1 << j):
                    aa *= p
                    cnt += 1
            if cnt >= 1:
                newc = coeff * cnt * ((rho - 1) ** (cnt - 1)) / Vi
                rec(idx + 1, aa, newc, counts + [cnt])

    rec(0, 1, 1.0, [])

    def rough(n):
        return n == 1 or spf[n] > Z

    def divisors(n):
        ds = [1]
        m = n
        while m > 1:
            p = spf[m]
            e = 0
            while m % p == 0:
                m //= p
                e += 1
            new = []
            pe = 1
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

    K = 40
    Uarr = [0.0] * (N + 1)
    for n in range(2, N + 1):
        for d in divisors(n):
            k = n // d
            if k <= K and mu[d] != 0:
                Uarr[n] += mu[d] * log(d)
    maxr = N // min(a for a, _ in entries)
    m = len(entries)
    G = np.zeros((m, maxr + 1), dtype=float)
    ca_vec = np.array([ca for _, ca in entries])
    for idx, (a, ca) in enumerate(entries):
        for r in range(1, maxr + 1):
            n = a * r
            if n <= N:
                G[idx, r] = ca * A[n] * Uarr[n]
    M = G @ G.T
    eigvals, eigvecs = np.linalg.eigh(M)
    order = np.argsort(eigvals)[::-1]
    eigvals = eigvals[order]
    eigvecs = eigvecs[:, order]
    ones = np.ones(m)
    Qr = float(ones @ M @ ones)
    T3W = float(np.sum(G))
    print(f"N={N}, K={K}, m={m}, maxr={maxr}")
    print(f"Qr={Qr:.6e}, T3W={T3W:.6e}, T3W^2/Qr={T3W*T3W/Qr:.6f}")
    print("mode  eigenvalue      Qr_fraction   T3W_projection   cosine(v,c_a)  cosine(v,1)")
    # right vector projection: G 1_r
    g1 = G @ np.ones(maxr + 1)
    for j in range(min(5, m)):
        lamj = eigvals[j]
        v = eigvecs[:, j]
        qr_frac = lamj * (ones @ v) ** 2 / Qr if Qr else 0.0
        # contribution to T3W via mode j: (1^T v)(v^T G 1_r)
        proj = (ones @ v) * (v @ g1)
        cos_ca = abs(v @ ca_vec) / (np.linalg.norm(v) * np.linalg.norm(ca_vec))
        cos_one = abs(v @ ones) / (np.linalg.norm(v) * np.sqrt(m))
        print(f"{j:4d}  {lamj:12.4e}  {qr_frac:12.5f}  {proj:15.4e}  "
              f"{cos_ca:12.5f}  {cos_one:11.5f}")
    print("entry a, c_a, top eigenvector entries (normalized):")
    v0 = eigvecs[:, 0]
    v0 = v0 / np.max(np.abs(v0)) if np.max(np.abs(v0)) else v0
    for i in range(min(m, 25)):
        print(f"  a={int(entries[i][0]):4d} c_a={entries[i][1]: .5e} v0={v0[i]: .5f}")


if __name__ == "__main__":
    main()
