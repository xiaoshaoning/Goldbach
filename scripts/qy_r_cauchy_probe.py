#!/usr/bin/env python3
"""Finite sign-preserving r-Cauchy QY probe.

Compute G(r)=sum_a c_a A(a r) U_K(a r + h), where
  A(n)=rough large-divisor convolution,
  U_K(n)=sum_{k<=K,k|n} mu(n/k) log(n/k),
  and compare
    Qr_signed = sum_r |G(r)|^2
    Qr_abs    = sum_r (sum_a |c_a| |A(ar)| U_K_abs(ar+h))^2
plus T3W^2 vs Qr_signed.  Finite diagnostic only.
"""
from math import log
from numeric_utils import sieve_mu_lam_spf



def main():
    N = 10000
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
    A = [0.0] * (N + 1)
    for n in range(2, N + 1):
        if not rough(n):
            continue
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
        val = 0.0
        for d in ds:
            if d <= U or not rough(d):
                continue
            ell = n // d
            if ell <= V or not rough(ell):
                continue
            md = mu[d]
            if md != 0:
                val += md * cV[ell]
        A[n] = val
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
    print("N=10000, entries band divisors=%d" % len(entries))
    print("K     T3W_signed/N  Qr_signed/N  Qr_abs/N   QrSigned/Abs  T3W^2/(R*Qr)")
    for K in (10, 20, 40, 80, 160):
        Uarr = [0.0] * (N + 1)
        Uabs = [0.0] * (N + 1)
        for n in range(2, N + 1):
            for d in divisors(n):
                k = n // d
                if k <= K and mu[d] != 0:
                    val = mu[d] * log(d)
                    Uarr[n] += val
                    Uabs[n] += abs(val)
        maxr = N // min(a for a, _ in entries)
        G = [0.0] * (maxr + 1)
        Gabs = [0.0] * (maxr + 1)
        T3W = 0.0
        for r in range(1, maxr + 1):
            s = 0.0
            sa = 0.0
            for a, ca in entries:
                n = a * r
                if n > N:
                    continue
                s += ca * A[n] * Uarr[n]
                sa += abs(ca) * abs(A[n]) * Uabs[n]
                T3W += ca * A[n] * Uarr[n]
            G[r] = s
            Gabs[r] = sa
        Qr = sum(x * x for x in G)
        Qabs = sum(x * x for x in Gabs)
        R = maxr
        ratio2 = T3W * T3W / (R * Qr) if Qr else 0.0
        print(f"{K:4d} {T3W/N:12.4f} {Qr/N:12.4f} {Qabs/N:11.4f} "
              f"{Qr/Qabs if Qabs else 0:12.5f} {ratio2:14.6f}")


if __name__ == "__main__":
    main()
