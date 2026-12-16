"""Item 2: verify Li-Liu (2.1) and split P_N = D_N + (off-diagonal part)."""
import numpy as np
from probe import sieve_lambda
from znchars import ZN


def main():
    N = 30
    z = ZN(N)
    print(f"N={N} phi={z.phi} odd chars={len(z.odd_ks())}")

    # (i) orthogonality identity (2.1) for random (n, m)
    rng = np.random.default_rng(1)
    odd = z.odd_ks()

    def chi_at(k, v):
        if v % 2 == 0:
            return 0j
        w = 0.0
        for i, p in enumerate(z.primes):
            r = v % p
            if r == 0:
                return 0j
            w += k[i] * z.logs[i][r] / z.orders[i]
        return np.exp(2j * np.pi * w)

    bad = 0
    for _ in range(2000):
        n, m = int(rng.integers(1, 5 * N)), int(rng.integers(1, 5 * N))
        lhs = (2.0 / z.phi) * sum(chi_at(k, n) * np.conj(chi_at(k, m)) for k in odd)
        ok = (np.gcd(n * m, N) == 1)
        rhs = (1.0 if (ok and (n - m) % N == 0) else 0.0) - (1.0 if (ok and (n + m) % N == 0) else 0.0)
        if abs(lhs - rhs) > 1e-9:
            bad += 1
    print(f"(i) orthogonality (2.1) on 2000 random (n,m): mismatches = {bad}")

    # (ii) the diagonal n=m of (2.1) for units: check 1_{n = -n mod N} = 0
    units = z.units
    selfneg = [a for a in units if (2 * a) % N == 0]
    print(f"(ii) units with n == -n mod {N}: {selfneg} (expect [] for N>=4)")

    # (iii) P_N(s,z) = D_N(s+z) + off-diagonal, at real s = z = 0.7 (Re(1/2+s)>1)
    X = 200000
    s0 = 0.7
    w = 0.5 + s0                     # 1.2
    lam = sieve_lambda(X)
    ns = np.arange(1, X + 1)
    a = lam[1:] * ns.astype(float) ** (-w)
    # sums by residue class mod N
    F = np.zeros(N, dtype=complex)
    np.add.at(F, ns % N, a)
    C = np.array([z.chi_of(k) for k in odd])        # odd chars x units
    idx_units = np.array([u % N for u in z.units])
    g = C @ F[idx_units]                             # g_chi = sum_n Lambda(n) chi(n) n^{-w}
    lhs = (2.0 / z.phi) * np.sum(g * g.conj())      # = (2/phi) sum_chi g_chi g_{chibar}
    D = float(np.sum((lam[1:][(ns % N != 0)]) ** 2 * ns[(ns % N != 0)] ** (-2 * w)))
    # RHS pieces: full double sum by orthogonality, restricted to unit residues
    U = np.array(z.units)
    Fn = F[(-np.arange(N)) % N]
    full = np.sum(F[U] ** 2) - np.sum(F[U] * Fn[U])
    # careful: sum_a F(a)^2 includes n,m both == a mod N (n=m allowed);
    # subtract D_N leaves n != m part of the "+" family; the "-" family is -sum_a F(a)F(-a)
    offdiag = full - D
    print(f"(iii) X={X}, w={w}")
    print(f"   (2/phi) sum_chi g gbar       = {lhs.real:.10f}")
    print(f"   full double sum via (2.1)    = {full.real:.10f}   (imag {full.imag:.2e})")
    print(f"   D_N(2s)                      = {D:.10f}")
    print(f"   off-diagonal part = full - D = {offdiag.real:.10f}")
    print(f"   check lhs == full : {abs(lhs - full) < 1e-7}")
    print(f"   check D_N > 0 and |offdiag| relative to full: {abs(offdiag)/abs(full):.4f}")


if __name__ == "__main__":
    main()
