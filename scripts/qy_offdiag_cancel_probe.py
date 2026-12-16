#!/usr/bin/env python3
"""Probe cancellation in the off-diagonal k!=k' part of QY.

For several N and K, build G_k(m) (see qy_k_scaling_probe) and compute
  Diag = sum_{m,k} |G_k(m)|^2
  OffSigned = sum_m ((sum_k G_k(m))^2 - sum_k G_k(m)^2)
  OffAbs    = sum_m sum_{k<k'} 2 |G_k(m)G_{k'}(m)|.
Report OffSigned/OffAbs (cancellation indicator) and OffSigned/Diag.
Finite diagnostic only.
"""
from numeric_utils import sieve_mu_lam_spf



def run_case(N, K, terms_data):
    mu, lam, spf, cV, W, divisors, rough = terms_data
    h = 2
    U = V = 5
    by_m = {}
    for k in range(1, K + 1):
        maxm = (N + h) // k
        for m in range(1, maxm + 1):
            n = k * m - h
            if n <= 2 or not rough(n):
                continue
            wn = W(n)
            if wn == 0.0:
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
            if val != 0.0:
                by_m.setdefault(m, []).append(val * wn)
    diag = 0.0
    off_signed = 0.0
    off_abs = 0.0
    for arr in by_m.values():
        s = sum(arr)
        sq = sum(x * x for x in arr)
        diag += sq
        off_signed += s * s - sq
        # absolute offdiag
        abs_sum = sum(abs(x) for x in arr)
        off_abs += abs_sum * abs_sum - sq
    return diag, off_signed, off_abs


def main():
    rho = 0.5
    P1 = [5, 7]
    P2 = [11, 13, 17]
    V1 = sum(1.0 / p for p in P1)
    V2 = sum(1.0 / p for p in P2)
    Z = 3
    V = 5
    maxN = 16002
    mu, lam, spf = sieve_mu_lam_spf(maxN + 2)
    cV = [0.0] * (maxN + 1)
    for d in range(V + 1, maxN + 1):
        if lam[d]:
            for mlt in range(d, maxN + 1, d):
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

    def W(n):
        return sum(c for a, c in entries if n % a == 0)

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

    data = (mu, lam, spf, cV, W, divisors, rough)
    print("N      K    Diag/N    OffSigned/N  OffAbs/N   Signed/Abs  Off/Diag")
    for N in (2000, 4000, 8000, 16000):
        K = int(N ** 0.4)
        diag, offs, offa = run_case(N, K, data)
        print(f"{N:5d} {K:4d} {diag/N:9.3f} {offs/N:10.3f} "
              f"{offa/N:10.3f} {offs/offa if offa else 0:10.4f} "
              f"{offs/diag if diag else 0:8.4f}")


if __name__ == "__main__":
    main()
