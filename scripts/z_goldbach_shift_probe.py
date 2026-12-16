#!/usr/bin/env python3
"""Finite probe of the k=1 growing-shift Goldbach correlation
C(N)=sum_{n<N} Lambda(n) mu(N-n) for even N.

Computes C via FFT convolution up to Nmax and reports block averages of
|C(N)|/N and rms/sqrt(N), a finite diagnostic (not a proof).
"""
import numpy as np
from numeric_utils import sieve_mu_lam_spf



def main():
    Nmax = 200000
    mu, lam, _ = sieve_mu_lam_spf(Nmax)
    # convolve lam (index 0..Nmax) with mu
    size = 1
    while size < 2 * (Nmax + 1):
        size *= 2
    A = np.fft.rfft(lam, size)
    B = np.fft.rfft(mu, size)
    conv = np.fft.irfft(A * B, size)[:2 * Nmax + 1]
    # C(N)=sum_{n=0}^N Lambda(n) mu(N-n), n>=2
    evens = np.arange(1000, Nmax + 1, 2)
    C = conv[evens]
    print(f"computed C(N) for even N up to {Nmax}")
    print("N-block      mean|C|/N     rms(C)/sqrt(N)   max|C|/N")
    blocks = [(1000, 5000), (5000, 20000), (20000, 50000),
              (50000, 100000), (100000, 200000)]
    for lo, hi in blocks:
        mask = (evens >= lo) & (evens < hi)
        vals = C[mask]
        Ns = evens[mask]
        if len(vals) == 0:
            continue
        mean_abs_over_N = np.mean(np.abs(vals) / Ns)
        rms_over_sqrt = np.sqrt(np.mean(vals ** 2)) / np.sqrt(np.mean(Ns))
        max_over_N = np.max(np.abs(vals) / Ns)
        print(f"{lo:6d}-{hi:6d}  {mean_abs_over_N:12.6f}  "
              f"{rms_over_sqrt:14.6f}  {max_over_N:12.6f}")
    print("(finite diagnostic only; C(N) is the k=1 growing-shift correlation)")


if __name__ == "__main__":
    main()
