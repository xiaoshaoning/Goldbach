#!/usr/bin/env python3
"""Compare AC2 zero-pair off-diagonal energy with a CUE spectral surrogate.

For q=11, T=30, logx=10/100, draw independent CUE spectra of the same
zero count per character (~27) mapped into [-T,T], compute the pair
kernel K_{ij}, and compare normalized ||K_off||_F^2/(T^2 log^2(qT))
with the actual Dirichlet-zero finite data.  Finite heuristic only.
"""
import math
import numpy as np


def cue_eigenangles(N, rng):
    Z = (rng.normal(size=(N, N)) + 1j * rng.normal(size=(N, N))) / math.sqrt(2)
    Q, R = np.linalg.qr(Z)
    d = np.diag(R)
    Q = Q * (d / np.abs(d)).conj()
    return np.angle(np.linalg.eigvals(Q))


def off_energy(spectra, T, logx):
    n = len(spectra)
    K = np.zeros((n, n), dtype=complex)
    for i in range(n):
        zi = spectra[i]
        for j in range(n):
            zj = spectra[j]
            diff = zi[:, None] - zj[None, :]
            w = 4.0 / (4.0 + diff * diff)
            K[i, j] = np.sum(w * np.exp(1j * logx * diff))
    off2 = float(np.sum(np.abs(K) ** 2) - np.sum(np.abs(np.diag(K)) ** 2))
    return off2


def main():
    rng = np.random.default_rng(3)
    q, T = 11, 30.0
    # approximate per-character zero count from data/finite range
    Nzero = 27
    print("trials/ CUE independent spectra, Nzero=27, q=11, T=30")
    for logx in [10.0, 100.0]:
        vals = []
        for _ in range(20):
            spectra = []
            for _ in range(q - 1):
                ang = cue_eigenangles(Nzero, rng)
                # map angles to [-T,T]
                spectra.append((ang / math.pi) * T)
            off2 = off_energy(spectra, T, logx)
            vals.append(off2 / (T * T * math.log(q * T) ** 2))
        print(f"logx={logx:5.1f}: normalized CUE mean={np.mean(vals):.4f} "
              f"range=({np.min(vals):.4f},{np.max(vals):.4f})")
    print("actual q=11 ratios: logx=10 -> 0.1620, logx=100 -> 0.0990")
    print("RMT CUE KERNEL PROBE COMPLETED (heuristic only)")


if __name__ == "__main__":
    main()
