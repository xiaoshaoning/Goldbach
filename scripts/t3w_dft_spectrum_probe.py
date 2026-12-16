#!/usr/bin/env python3
"""Finite DFT/spectral probe of T3W as additive correlation.

Builds G(n)=A(n)W(n) and F(n)=sum_{k<=K, k m=n} mu(m)log(m) via the
shared finite LWW model, then computes
    T3W = sum_n G(n) F(n+h)
by FFT and reports spectral energy, absolute spectral sum, and cancellation
ratio at N=4000,K=40. Finite diagnostic only.
"""
import numpy as np

from lww_finite_model import build_FG


def main():
    N = 4000
    h = 2
    K = 40
    F, G = build_FG(N, h, K)
    Msize = 1
    while Msize < N + h + 1:
        Msize *= 2
    direct = float(np.dot(G[:N - h + 1], F[h:N + 1]))
    Fhat = np.fft.rfft(F, Msize)
    Ghat = np.fft.rfft(G, Msize)
    spec = Fhat * np.conj(Ghat)
    corr = np.fft.irfft(spec, Msize)
    c_pos = corr[h % Msize]
    c_neg = corr[(-h) % Msize]
    net = np.sum(np.abs(spec)) / Msize
    print(f"N={N}, K={K}, h={h}, M={Msize}")
    print(f"direct correlation T3W={direct:.8f}")
    print(f"FFT corr[+h]={c_pos:.8f}, corr[-h]={c_neg:.8f}")
    print(f"absolute spectral sum (1/M)sum|Fhat Ghat*|={net:.6f} (much larger than |T3W|)")
    print(f"T3W/spectral_abs={direct/net if net else 0:.6f}")
    coeff = np.abs(spec)
    idx = np.arange(len(spec))
    for lim in (1, 5, 10, 50):
        frac = np.sum(coeff[idx <= lim]) / np.sum(coeff)
        print(f"  frequency |r|<={lim}: fraction of |spectral| sum = {frac:.4f}")


if __name__ == "__main__":
    main()
