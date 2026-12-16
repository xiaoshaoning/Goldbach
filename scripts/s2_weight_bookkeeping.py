#!/usr/bin/env python3
"""Bookkeeping for the log-weighted S2 error and small numerical probe.

S2 error has the form
    E = sum_{k<=K} mu(k) (log N - log k) D_k,   K = N^{theta'}.
We compare:
  (1) constant cumulative bound E_abs(t)=sum_{k<=t}|D_k| <= N L^{-A}:
      summation by parts / triangle gives N L^{1-A} (one lost log);
  (2) decayed cumulative E_abs(t) <= N L^{-A} t^{-delta}:
      weighted sum bounded by N L^{-A}/delta (no lost log).
Also a small finite twin numerical probe D_k for h=2.
"""

from math import log


def sieve_lam_mu(nmax: int):
    spf = list(range(nmax + 1))
    for i in range(2, int(nmax ** 0.5) + 1):
        if spf[i] == i:
            for j in range(i * i, nmax + 1, i):
                if spf[j] == j:
                    spf[j] = i
    lam = [0.0] * (nmax + 1)
    mu = [1] * (nmax + 1)
    for n in range(2, nmax + 1):
        m = n
        fac = []
        while m > 1:
            p = spf[m]
            e = 0
            while m % p == 0:
                m //= p
                e += 1
            fac.append((p, e))
        if len(fac) == 1:
            p, e = fac[0]
            lam[n] = log(p)
        sign = 1
        squarefree = True
        for p, e in fac:
            if e > 1:
                squarefree = False
                break
            sign = -sign
        mu[n] = sign if squarefree else 0
    mu[1] = 1
    return lam, mu


def totient(k: int) -> int:
    m = k
    res = k
    p = 2
    while p * p <= m:
        if m % p == 0:
            while m % p == 0:
                m //= p
            res -= res // p
        p += 1
    if m > 1:
        res -= res // m
    return res


def main() -> None:
    print("symbolic weighted-sum bookkeeping:")
    # Use abstract N, L=log N, K=N^{theta'} with log K = theta' L.
    # constant cumulative bound:
    print("  constant E_abs(t) <= N L^-A: summation by parts gives "
          "N L^(1-A) (requires A>1 for o(N)).")
    print("  decayed E_abs(t) <= N L^-A t^-delta: gives N L^-A/delta "
          "(requires only A>0).")
    print("  absolute termwise Hughes bound (N/k)L^-c accumulated up to K: "
          "N L^(1-c) log K ~ N L^(2-c); not enough unless cancellation.")

    N = 50000
    lam, mu = sieve_lam_mu(N)
    h = 2
    T = sum(lam[f] * mu[f + h] for f in range(2, N - h + 1))
    K = int(N ** 0.5)
    print(f"\nsmall numerical probe N={N}, h={h}, K=sqrt(N)={K}:")
    print(f"  T_h=sum Lambda(f)mu(f+h)={T:.3f}")
    cum_abs = 0.0
    weighted_signed = 0.0
    weighted_abs = 0.0
    maxD = 0.0
    for k in range(1, K + 1):
        if mu[k] == 0:
            continue
        # sum f in [2,N-h] with f == -h mod k
        start = (-h) % k
        if start < 2:
            start += ((2 - start + k - 1) // k) * k
        if start > N - h:
            Ak = 0.0
        else:
            Ak = 0.0
            for f in range(start, N - h + 1, k):
                Ak += lam[f] * mu[f + h]
        # cp: expected average; use phi(k), with k odd/coprime to h
        if k % 2 == 1:
            exp = T / totient(k)
        else:
            exp = 0.0
        Dk = Ak - exp
        maxD = max(maxD, abs(Dk))
        cum_abs += abs(Dk)
        c = log(N / k)
        weighted_signed += mu[k] * c * Dk
        weighted_abs += c * abs(Dk)
    L = log(N)
    print(f"  max |D_k|={maxD:.3f}, sum|D_k|={cum_abs:.3f}, "
          f"sum|D_k|/N={cum_abs/N:.4f}")
    print(f"  weighted signed={weighted_signed:.3f}, weighted abs="
          f"{weighted_abs:.3f}, logN={L:.3f}")
    print("  (finite probe only; cannot prove uniformity)")


if __name__ == "__main__":
    main()
