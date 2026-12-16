"""Item 1: the real (Z-side) Gram matrix of the Li-Liu character family on the strip.

G_{chi,psi} = sum_{sigma in {1/log N, 1/8}} int_R u_chi(s) conj(u_psi(s)) dt,
  s = sigma + i t,  u_chi(s) = (L'/L)(1/2 + s, chi) / (1 + s),
odd characters chi mod N (N squarefree even).

L(s,chi) = N^{-s} sum_{a in units} chi(a) zeta(s, a/N)  (Hurwitz zeta, Euler-Maclaurin)
zeta'(s,a/N) by central difference in s.
"""
import numpy as np
import math
from probe import singular_series
from znchars import ZN

BERN = [1/6, -1/30, 1/42, -1/30, 5/66, -691/2730, 7/6, -3617/510, 43867/798, -174611/330]
FACT = [math.factorial(2 * k) for k in range(1, len(BERN) + 1)]


def zeta_em(s, q, M, K=10):
    """Hurwitz zeta(s, q) for complex scalar s and real array q in (0,1)."""
    q = np.asarray(q, dtype=float)
    tot = np.zeros(q.shape, dtype=complex)
    for n in range(M):
        tot += (n + q) ** (-s)
    x = (M + q).astype(complex)
    tot += x ** (1 - s) / (s - 1) + 0.5 * x ** (-s)
    rising = None
    for k in range(1, K + 1):
        if k == 1:
            rising = s * np.ones_like(x)
        else:
            for i in range(2 * k - 3, 2 * k - 1):
                rising = rising * (s + i)
        tot += BERN[k - 1] / FACT[k - 1] * rising * x ** (-s - 2 * k + 1)
    return tot


def hurwitz_and_deriv(s, q, M, h=1e-5):
    z0 = zeta_em(s, q, M)
    zp = zeta_em(s + h, q, M)
    zm = zeta_em(s - h, q, M)
    return z0, (zp - zm) / (2 * h)


class OddChars:
    """Odd characters mod squarefree even N, with an FFT character transform.

    For N squarefree the unit group is prod_p (Z/p)^* = prod_p Z/(p-1), so
    character sums over all odd characters are a multidimensional DFT of the
    array on G indexed by exponent tuples.  This avoids materialising the
    |E| x phi character table (which is ~68 GB for N = 510510).
    """

    def __init__(self, N):
        self.z = ZN(N)
        self.N = N
        self.q = np.array(self.z.units, dtype=float) / N
        self.logN = math.log(N)
        self.phi = self.z.phi
        self._dims = tuple(self.z.orders)
        strides = [1] * len(self._dims)
        for i in range(len(self._dims) - 2, -1, -1):
            strides[i] = strides[i + 1] * self._dims[i + 1]
        # flat C-order index of each unit in the exponent tuple (e_0,...,e_{r-1})
        self._unit_flat = (self.z.exps * np.array(strides)).sum(axis=1)
        idx = np.arange(self.phi)
        parity = np.zeros(self.phi, dtype=np.int8)
        for j, st in enumerate(strides):
            parity ^= ((idx // st) % self._dims[j]) & 1
        self._odd_flat = np.nonzero(parity == 1)[0]
        self.m = len(self._odd_flat)

    def _transform(self, vals):
        """Return all character sums (sum_a chi_k(a) vals_a) indexed by flat k."""
        arr = np.empty(self.phi, dtype=complex)
        arr[self._unit_flat] = vals
        return (np.fft.ifftn(arr.reshape(self._dims)) * self.phi).ravel()

    def g(self, s, h=1e-5):
        """(L'/L)(s, chi) for all odd chi at the common point s (complex)."""
        M = int(max(20, 2.5 * abs(s.imag) + 12))
        z0, zd = hurwitz_and_deriv(s, self.q, M, h=h)
        A = self._transform(z0)[self._odd_flat]
        Ad = self._transform(zd)[self._odd_flat]
        return Ad / A - self.logN


def gram(ch, sigmas, T=30.0, dt=0.25):
    ts = np.arange(-T, T + 1e-9, dt)
    G = np.zeros((ch.m, ch.m), dtype=complex)
    for sig in sigmas:
        for t in ts:
            s_ll = 0.5 + sig + 1j * t          # argument of L'/L
            g = ch.g(s_ll)
            u = g / (1 + sig + 1j * t)
            G += dt * np.outer(u, u.conj())
    return G


def report(N, T=30.0, dt=0.25):
    ch = OddChars(N)
    sigN = 1.0 / math.log(N)
    print(f"N={N} phi={ch.phi} |E|={ch.m} sigma_N={sigN:.5f}")
    for label, sigmas in (("sigma_N", [sigN]), ("1/8", [0.125]), ("both", [sigN, 0.125])):
        G = gram(ch, sigmas, T=T, dt=dt)
        ev = np.linalg.eigvalsh(G)
        tr = ev.sum()
        lmax = ev.max()
        normP = 2 * lmax / ch.phi
        S = singular_series(N)
        Lam = math.sqrt(S * math.log(N) ** 3 / N)
        print(f"  [{label:8s}] lam_max={lmax.real:.4f} tr={tr.real:.4f} "
              f"eff.rank={tr.real/lmax.real:.2f} (|E|={ch.m})  "
              f"||P_N||=(2/phi)lmax={normP.real:.4f}  Lambda_N={Lam:.4f}  "
              f"ratio={normP.real/Lam:.3f}  herm_err={np.abs(G-G.conj().T).max():.1e}")
        if label == "both":
            print("     top 8 eigenvalues:", np.round(ev[-8:].real, 4))
    return ch


if __name__ == "__main__":
    import sys
    report(int(sys.argv[1]) if len(sys.argv) > 1 else 6006)
