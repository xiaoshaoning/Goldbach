"""A1: finite-model norms of P_N, D_N, K_N and T_N = P_N - D_N - K_N.

Kernel operators on the Hardy boundary of the strip, discretised by Nystrom on the
two boundary lines sigma in {sigma_N, 1/8}.  Kernel formulas:
  P_N(s,zbar) = (2/phi(N)) sum_{odd chi} (L'/L)(1/2+s,chi) conj((L'/L)(1/2+z,chi))
  D_N(s+zbar) = sum_{(n,N)=1} Lambda(n)^2 n^{-1-s-zbar}
  K_N(s,zbar) = S(N) (pi/N)^{s+zbar} P_N^Euler(s+zbar) zeta(1-s-zbar) X1(s) X1(zbar)
      P_N^Euler(w) = prod_{p>2, p nmid N} (1 + p^{-w}/(p-2)),
      X1(s) = Gamma((3/2-s)/2)/Gamma((3/2+s)/2).
  (K_N formula verified numerically against the Beta definition K^- (4.4): ratio 1.0.)
"""
import math
import numpy as np
import mpmath as mp
from gram_z import OddChars, singular_series, BERN, FACT

LIMIT = 2_000_000

def primes_upto(L):
    s = np.ones(L + 1, dtype=bool)
    s[:2] = False
    for i in range(2, int(L ** 0.5) + 1):
        if s[i]:
            s[i * i::i] = False
    return np.nonzero(s)[0].astype(np.int64)


def factor(N):
    fs, x, p = [], N, 2
    while p * p <= x:
        if x % p == 0:
            fs.append(p)
            while x % p == 0:
                x //= p
        p += 1
    if x > 1:
        fs.append(x)
    return fs


def zeta_arr(s, M=80):
    s = np.asarray(s, dtype=complex)
    out = np.zeros_like(s)
    for n in range(1, M + 1):
        out += float(n) ** (-s)
    x = float(M + 1)
    out += x ** (1 - s) / (s - 1) + 0.5 * x ** (-s)
    rising = np.ones_like(s)
    for k in range(1, 11):
        if k == 1:
            rising = s.copy()
        else:
            for i in range(2 * k - 3, 2 * k - 1):
                rising = rising * (s + i)
        out += (BERN[k - 1] / FACT[k - 1]) * rising * x ** (-s - 2 * k + 1)
    return out


def D_zeta_arr(N, ws_np, pr_small):
    """D_N(w) accurately: (zeta'/zeta)'(1+w) - G - p|N terms."""
    s = 1 + np.asarray(ws_np, dtype=complex)
    h = 1e-5
    z0 = zeta_arr(s); zp = zeta_arr(s + h); zm = zeta_arr(s - h)
    z1 = (zp - zm) / (2 * h)
    z2 = (zp - 2 * z0 + zm) / (h * h)
    res = z2 / z0 - (z1 / z0) ** 2
    sel = np.array(list(pr_small))
    lps = np.log(sel.astype(float))
    z = np.exp(-s[:, None] * lps[None, :])
    G = np.sum(lps ** 2 * z ** 2 / (1 - z) ** 2, axis=1)
    out = res - G
    for p in factor(N):
        lp = math.log(p); zz = p ** (-s)
        out -= lp * lp * zz / (1 - zz)
    return out



def X1(s):
    s = mp.mpc(s)
    return complex(mp.gamma((mp.mpf(1.5) - s) / 2) / mp.gamma((mp.mpf(1.5) + s) / 2))


def zeta1mw(w):
    return complex(mp.zeta(1 - complex(w)))


def build(N, T=12.0, dt=0.25, PL=LIMIT, accurate_tail=False):
    """Nystrom matrices (A_P, A_D, A_K, A_T) for the indicator N.

    PL is the prime cutoff for the Euler product P_N^Euler; accurate_tail
    selects the Ei(1) tail (w log P) instead of the crude asymptotic.
    """
    import gc
    ch = OddChars(N)
    sigN = 1.0 / math.log(N)
    sigmas = [sigN, 0.125]
    ts = np.arange(-T, T + 1e-9, dt)
    wts = np.full(len(ts), dt); wts[0] *= 0.5; wts[-1] *= 0.5
    nodes, weights = [], []
    for sg in sigmas:
        for t, w in zip(ts, wts):
            nodes.append(sg + 1j * t)
            weights.append(w)
    nodes = np.array(nodes); weights = np.array(weights)
    n = len(nodes)
    sw = np.sqrt(weights)
    U = np.zeros((n, ch.m), dtype=complex)
    for i, s in enumerate(nodes):
        g = ch.g(0.5 + s)
        U[i] = g / (1 + s)
    A_P = (2.0 / ch.phi) * (np.outer(sw, sw) * (U @ U.conj().T))
    del U; gc.collect()
    wmat = nodes[:, None] + nodes.conj()[None, :]
    reals = sorted(set(np.round(wmat.real.ravel(), 12)))
    imags = sorted(set(np.round(wmat.imag.ravel(), 12)))
    ws = [complex(a, b) for a in reals for b in imags]
    pr = primes_upto(PL)
    pr_small = primes_upto(60000)
    sel = np.array([p for p in pr if p > 2 and N % p != 0])
    del pr; gc.collect()
    pf = sel.astype(float); lps = np.log(pf)
    LPv = np.zeros(len(ws), dtype=complex)
    for i, w in enumerate(ws):
        e = np.exp(-w * lps)
        LPv[i] = np.sum(np.log1p(e / (pf - 2.0)))
    Pmax = float(sel[-1])
    logPmax = math.log(Pmax)
    for i, w in enumerate(ws):
        if accurate_tail:
            LPv[i] += complex(mp.e1(w * logPmax)) if abs(w) > 0 else 0.0
        else:
            LPv[i] += Pmax ** (-w) / (w * logPmax)
    Dv = D_zeta_arr(N, np.array(ws), pr_small)
    Dtab = {(round(w.real, 12), round(w.imag, 12)): v for w, v in zip(ws, Dv)}
    LP = {(round(w.real, 12), round(w.imag, 12)): v for w, v in zip(ws, LPv)}
    zv = np.array([zeta1mw(w) for w in ws])
    ZT = {(round(w.real, 12), round(w.imag, 12)): v for w, v in zip(ws, zv)}
    x1 = np.array([X1(s) for s in nodes])
    SN = singular_series(N)
    A_D = np.zeros((n, n), dtype=complex)
    A_K = np.zeros((n, n), dtype=complex)
    for i in range(n):
        for j in range(n):
            w = wmat[i, j]
            key = (round(w.real, 12), round(w.imag, 12))
            den = (1 + nodes[i]) * (1 + nodes[j].conjugate())
            A_D[i, j] = Dtab[key] / den
            A_K[i, j] = SN * (math.pi / N) ** w * np.exp(LP[key]) * ZT[key] * x1[i] * x1[j].conjugate() / den
    A_D = np.outer(sw, sw) * A_D
    A_K = np.outer(sw, sw) * A_K
    A_T = A_P - A_D - A_K
    return A_P, A_D, A_K, A_T


def report(N, T=12.0, dt=0.25):
    A_P, A_D, A_K, A_T = build(N, T, dt)
    Lam = math.sqrt(singular_series(N) * math.log(N) ** 3 / N)
    print(f"N={N} Lambda_N={Lam:.4f}")
    for name, A in (("P", A_P), ("D", A_D), ("K", A_K), ("T=P-D-K", A_T)):
        A = (A + A.conj().T) / 2
        ev = np.linalg.eigvalsh(A)
        print(f"   {name:8s}: lam_max={ev[-1].real:10.3f} lam_min={ev[0].real:10.3f} "
              f"tr={ev.sum().real:10.3f} |max|={np.abs(ev).max():10.3f}")
    return A_P, A_D, A_K, A_T


if __name__ == "__main__":
    import sys
    N = int(sys.argv[1]) if len(sys.argv) > 1 else 2310
    report(N, T=float(sys.argv[2]) if len(sys.argv) > 2 else 12.0,
           dt=float(sys.argv[3]) if len(sys.argv) > 3 else 0.25)
