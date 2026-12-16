"""Finite tests of Stickelberger/discriminant and Weil/GX cohomological bounds.

For p=3,5,7, monic Q of degree d and h in M_D (D<d):
  - verify mu(Q-h) = (-1)^d Legendre(Disc(Q-h)) over F_p;
  - compute S = sum_{h in M_D} mu(Q-h);
  - compare |S| with p^{D/2}, the Deligne discriminant bound
    (2d-2)^D p^{D/2}, and the Gou-Wang-Xu s=1 bound
    10^{D+2d+1} p^{3D/4+3}.
Finite small cases only; no asymptotic proof.
"""
import sys

sys.path.insert(0, '.')
from smallff import SmallField


def det_mod(mat, p):
    n = len(mat)
    a = [row[:] for row in mat]
    det = 1
    for i in range(n):
        piv = None
        for r in range(i, n):
            if a[r][i] % p:
                piv = r
                break
        if piv is None:
            return 0
        if piv != i:
            a[i], a[piv] = a[piv], a[i]
            det = (-det) % p
        pv = a[i][i] % p
        det = det * pv % p
        inv = pow(pv, -1, p)
        for r in range(i + 1, n):
            if a[r][i]:
                factor = a[r][i] * inv % p
                for c in range(i, n):
                    a[r][c] = (a[r][c] - factor * a[i][c]) % p
    return det % p


def resultant(f, g, p):
    """Sylvester matrix determinant, coefficients low -> high."""
    m = len(f) - 1
    n = len(g) - 1
    if m < 0 or n < 0:
        return 0
    fd = list(reversed(f))
    gd = list(reversed(g))
    size = m + n
    mat = [[0] * size for _ in range(size)]
    for r in range(n):
        for j in range(m + 1):
            mat[r][r + j] = fd[j] % p
    for r in range(m):
        for j in range(n + 1):
            mat[n + r][r + j] = gd[j] % p
    return det_mod(mat, p)


def derivative(f, p):
    return fg_trim([(i * f[i]) % p for i in range(1, len(f))] or [0])


def fg_trim(a):
    a = list(a)
    while len(a) > 1 and a[-1] == 0:
        a.pop()
    return a


def discriminant(f, p):
    d = len(f) - 1
    if d <= 0:
        return 0
    res = resultant(f, derivative(f, p), p)
    sign = -1 if (d * (d - 1) // 2) % 2 else 1
    return (sign * res) % p


def legendre(a, p):
    a %= p
    if a == 0:
        return 0
    r = pow(a, (p - 1) // 2, p)
    return 1 if r == 1 else -1


def run_case(p, d, D):
    field = SmallField(p, max(d, D))
    Q = [0] * d + [1]
    S = 0
    mismatches = 0
    nonzero = 0
    for h in field.polys[D]:
        f = field.sub(Q, h)
        mu_tab = field.mu[d][field.encode(f)]
        disc = discriminant(f, p)
        mu_disc = ((-1) ** d) * legendre(disc, p) if disc else 0
        if mu_tab != mu_disc:
            mismatches += 1
        S += mu_tab
        if mu_tab:
            nonzero += 1
    count = p ** D
    sqrt_bound = p ** (D / 2.0)
    deligne = (max(1, 2 * d - 2)) ** D * sqrt_bound
    gx = 10.0 ** (D + 2 * d + 1) * p ** (3 * D / 4.0 + 3)
    print(f"  p={p} d={d} D={D} #h={count:5d} mismatches={mismatches} "
          f"|S|={abs(S):4d} nz={nonzero:4d} "
          f"|S|/p^(D/2)={abs(S)/sqrt_bound:7.3f} "
          f"GX/|S|={gx/max(1,abs(S)):9.2e} "
          f"Deligne/|S|={deligne/max(1,abs(S)):9.2e}")


if __name__ == "__main__":
    print("Stickelberger/discriminant and cohomological-bound probe:")
    cases = [
        (3, 4, 1), (3, 4, 2), (3, 4, 3),
        (3, 5, 2), (3, 5, 3), (3, 6, 3), (3, 6, 4),
        (5, 4, 1), (5, 4, 2), (5, 4, 3),
        (5, 5, 2), (5, 5, 3), (5, 6, 3), (5, 6, 4),
        (7, 4, 1), (7, 4, 2), (7, 4, 3),
    ]
    for p, d, D in cases:
        run_case(p, d, D)
