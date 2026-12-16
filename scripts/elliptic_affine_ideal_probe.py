#!/usr/bin/env python3
"""Finite probe: affine elliptic-curve coordinate ring A=F_q[E\\{O}].

For E: y^2=x^3+A x+B over F_p:
- compute N_k=#E(F_{p^k}) from Frobenius recurrence a_k=a a_{k-1}-p a_{k-2};
- affine closed-point counts B_n via Mobius inversion from N_k-1;
- expand zeta_A(T)=prod_n (1-T^n)^(-B_n) and compare with
  Z_E(T)(1-T)=P_E(T)/(1-pT), P_E(T)=1-aT+pT^2;
- compare ideal-Mobius coefficients 1/zeta_A(T)=(1-pT)/P_E(T)
  with direct squarefree-ideal counts for degrees <=2;
- compute group order of E(F_p) (= class group of A).
Finite diagnostic only.
"""
import math


def curve_points(p, A, B):
    pts = []
    for x in range(p):
        rhs = (x * x * x + A * x + B) % p
        for y in range(p):
            if (y * y - rhs) % p == 0:
                pts.append((x, y))
    return pts


def series_mul(a, b, N):
    out = [0] * (N + 1)
    for i, ai in enumerate(a):
        if ai == 0:
            continue
        for j, bj in enumerate(b):
            if i + j > N:
                break
            out[i + j] += ai * bj
    return out


def series_inv(a, N):
    # a[0]=1
    out = [0] * (N + 1)
    out[0] = 1
    for n in range(1, N + 1):
        s = 0
        for k in range(1, n + 1):
            s += a[k] * out[n - k]
        out[n] = -s
    return out


def main():
    p = 5
    A, B = 1, 1
    N1_raw = len(curve_points(p, A, B)) + 1  # + O
    a = p + 1 - N1_raw
    print(f"E: y^2=x^3+{A}x+{B} over F_{p}: #E(F_p)={N1_raw}, a_p={a}")
    Nmax = 6
    # alpha^k+beta^k recurrence
    s = [0] * (Nmax + 1)
    s[0] = 2
    s[1] = a
    for k in range(2, Nmax + 1):
        s[k] = a * s[k - 1] - p * s[k - 2]
    Ns = [0] * (Nmax + 1)
    for k in range(1, Nmax + 1):
        Ns[k] = p ** k + 1 - s[k]
    aff = [0] * (Nmax + 1)
    for k in range(1, Nmax + 1):
        aff[k] = Ns[k] - 1  # remove rational O
    print("k  #E(F_{p^k})  #affine  a_k")
    for k in range(1, Nmax + 1):
        print(f"{k} {Ns[k]:10d} {aff[k]:8d} {s[k]:6d}")

    # closed point counts B_n: aff[k] = sum_{d|k} d B_d
    # simple integer mobius
    def mu_int(n):
        if n == 1:
            return 1
        cnt = 0
        m = n
        d = 2
        while d * d <= m:
            if m % d == 0:
                m //= d
                cnt += 1
                if m % d == 0:
                    return 0
                while m % d == 0:
                    m //= d
            d += 1
        if m > 1:
            cnt += 1
        return -1 if cnt % 2 else 1
    Bn = [0] * (Nmax + 1)
    for n in range(1, Nmax + 1):
        tot = sum(mu_int(d) * aff[n // d] for d in range(1, n + 1) if n % d == 0)
        assert tot % n == 0
        Bn[n] = tot // n
    print("closed point counts B_n:", Bn[1:])

    # zeta_A = prod_n (1-T^n)^(-B_n) truncated
    N = Nmax
    zeta = [1] + [0] * N
    for n in range(1, N + 1):
        if Bn[n] == 0:
            continue
        # (1 - T^n)^(-B) = sum_{j>=0} binom(B+j-1,j) T^{n j}
        factor = [0] * (N + 1)
        for j in range(N // n + 1):
            coeff = math.comb(Bn[n] + j - 1, j) if Bn[n] > 0 else (1 if j == 0 else 0)
            factor[j * n] = coeff
        zeta = series_mul(zeta, factor, N)
    print("zeta_A coefficients (ideals by degree):", zeta)

    # compare with P_E(T)/(1-pT)
    P = [1, -a, p] + [0] * (N - 2)
    invden = [1] + [p ** i for i in range(1, N + 1)]
    closed_form = series_mul(P, invden, N)
    print("P_E/(1-pT) coefficients:          ", closed_form)
    print("zeta equality up to degree", N, ":", zeta == closed_form)
    # ideal Mobius series = (1-pT)/P_E
    num = [1, -p] + [0] * (N - 1)
    invP = series_inv([P[i] if i < len(P) else 0 for i in range(N + 1)], N)
    mu_series = series_mul(num, invP, N)
    print("ideal mu coefficients 1/zeta_A:   ", mu_series)
    # direct degree1,2 squarefree ideal counts
    b1 = -Bn[1]
    b2 = -Bn[2] + math.comb(Bn[1], 2)
    print(f"direct mu sums deg1={b1}, deg2={b2}; series deg1={mu_series[1]}, deg2={mu_series[2]}")
    assert b1 == mu_series[1] and b2 == mu_series[2]
    print("group order |E(F_p)| = class number h(A) =", N1_raw)


if __name__ == "__main__":
    main()
