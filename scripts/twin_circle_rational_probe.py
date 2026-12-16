#!/usr/bin/env python3
"""Finite circle-method diagnostic for T3W rational frequencies.

Builds the same F_K(n) (truncated Lambda) and G(n)=A(n)W(n) as
t3w_dft_spectrum_probe.py for N=3000,K=40,h=2, then evaluates
    Fhat(a/q)=sum_{n<=N} F(n)e(-a n/q),
    Ghat(a/q)=sum_{n<=N} G(n)e(-a n/q)
at all reduced rationals a/q with q<=Qmax (major-arc candidates) and at
random grid/rational minor-arc frequencies. Reports maxima and RMS relative
to l1 norms and grid Parseval. Finite diagnostic only; no proof.
"""
import math
import random
import numpy as np

from lww_finite_model import build_FG



def eval_rat(arr, q, a, N):
    # sum_{n<=N} arr[n] e(-a n/q), grouped by residue mod q
    res = np.zeros(q, dtype=float)
    for r in range(1, N + 1):
        res[r % q] += arr[r]
    th = -2.0 * math.pi * a / q
    out = 0.0 + 0.0j
    for r in range(q):
        out += res[r] * complex(math.cos(th * r), math.sin(th * r))
    return out


def main():
    N = 3000
    h = 2
    K = 40
    Qmax = 20
    F, G = build_FG(N, h, K)
    # T3W = sum_n G(n) F(n+h) for n <= N-h
    direct = float(np.dot(G[:N - h + 1], F[h:N + 1]))
    l1F = float(np.sum(np.abs(F)))
    l1G = float(np.sum(np.abs(G)))
    print(f"N={N}, K={K}, h={h}; direct T3W(~)={direct:.4f}")
    print(f"l1F={l1F:.3f}, l1G={l1G:.3f}")

    # grid FFT Parseval / spectral scale
    M = 1
    while M < len(F):
        M *= 2
    Fh = np.fft.rfft(F, M)
    Gh = np.fft.rfft(G, M)
    spec = Fh * np.conj(Gh)
    print(f"grid (1/M)sum|Fhat Ghat*| = {np.sum(np.abs(spec))/M:.3f}, "
          f"max|Fhat|={np.max(np.abs(Fh)):.3f}, max|Ghat|={np.max(np.abs(Gh)):.3f}")

    print("\nRational frequencies q<=Qmax (major-arc candidates):")
    major_maxF = 0.0
    major_maxG = 0.0
    major_maxProd = 0.0
    vals = []
    for q in range(1, Qmax + 1):
        for a in range(q):
            if math.gcd(a, q) != 1 and not (q == 1 and a == 0):
                continue
            Fv = eval_rat(F, q, a, N)
            Gv = eval_rat(G, q, a, N)
            vals.append((q, a, abs(Fv), abs(Gv), abs(Fv * Gv.conjugate())))
            major_maxF = max(major_maxF, abs(Fv))
            major_maxG = max(major_maxG, abs(Gv))
            major_maxProd = max(major_maxProd, abs(Fv * Gv.conjugate()))
        # per-q max summary
        qvals = [v for v in vals if v[0] == q]
        if qvals:
            mf = max(v[2] for v in qvals)
            mg = max(v[3] for v in qvals)
            mp = max(v[4] for v in qvals)
            print(f"  q={q:2d}: max|Fhat|={mf:9.3f} ({mf/l1F:.3f} l1F), "
                  f"max|Ghat|={mg:9.3f}, max|Fhat Ghat*|={mp:12.3f}")
    print(f"SUMMARY rational q<={Qmax}: maxF/l1F={major_maxF/l1F:.4f}, "
          f"maxG/l1G={major_maxG/l1G:.4f}, maxProd={major_maxProd:.3f}")

    print("\nRandom/minor frequencies (random a/q with q in [Qmax+1,500]):")
    rng = random.Random(12345)
    minor_F = []
    minor_G = []
    minor_P = []
    for _ in range(100):
        q = rng.randint(Qmax + 1, 500)
        a = rng.randrange(1, q)
        while math.gcd(a, q) != 1:
            a = rng.randrange(1, q)
        Fv = eval_rat(F, q, a, N)
        Gv = eval_rat(G, q, a, N)
        minor_F.append(abs(Fv))
        minor_G.append(abs(Gv))
        minor_P.append(abs(Fv * Gv.conjugate()))
    print(f"  rms|F|={math.sqrt(sum(x*x for x in minor_F)/len(minor_F)):.3f}, "
          f"max|F|={max(minor_F):.3f} ({max(minor_F)/l1F:.4f} l1F)")
    print(f"  rms|G|={math.sqrt(sum(x*x for x in minor_G)/len(minor_G)):.3f}, "
          f"max|G|={max(minor_G):.3f} ({max(minor_G)/max(l1G,1e-9):.4f} l1G)")
    print(f"  rms|F G*|={math.sqrt(sum(x*x for x in minor_P)/len(minor_P)):.3f}, "
          f"max|F G*|={max(minor_P):.3f}")
    print("(finite diagnostic only; no proof of minor/major arc bounds)")


if __name__ == "__main__":
    main()
