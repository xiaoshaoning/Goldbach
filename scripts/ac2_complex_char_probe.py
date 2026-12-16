#!/usr/bin/env python3
"""Finite prime-modulus complex-character diagnostic for AC2/C2.

Finds zeros in |Im s|<=T of all Dirichlet characters mod small primes
q=5,7,11 (principal plus primitive complex/real), then computes
    F_{q,a}(x,T)=sum_{chi1,chi2 mod q} chi1(a)chi2(a)
      sum_{rho1,rho2, |Im|<=T} 4/(4+(g1-g2)^2) x^{i(g1-g2)}
for log x in {0,10,100}, and reports max_a vs average and phi(q)T scaling.
Finite diagnostic only; no proof of AC2/C2.
"""
import math
import mpmath as mp

mp.mp.dps = 20


def primitive_root(q):
    for g in range(2, q):
        s = set()
        x = 1
        for _ in range(q - 1):
            s.add(x)
            x = (x * g) % q
        if len(s) == q - 1:
            return g
    raise ValueError(q)


def char_table(q, k):
    g = primitive_root(q)
    logs = {}
    x = 1
    for j in range(q - 1):
        logs[x] = j
        x = (x * g) % q
    chi = [0] * q
    for n in range(1, q):
        j = logs[n]
        ang = 2.0 * math.pi * k * j / (q - 1)
        chi[n] = complex(math.cos(ang), math.sin(ang))
    return chi


def find_zeros_strip(chi, T, step=0.5):
    ts = []
    absv = []
    t = -T
    while t <= T + 1e-9:
        v = mp.dirichlet(mp.mpf('0.5') + 1j * t, chi)
        ts.append(t)
        absv.append(float(abs(v)))
        t += step
    zeros = []
    for i in range(1, len(ts) - 1):
        if absv[i] <= absv[i - 1] and absv[i] <= absv[i + 1] and absv[i] < 3.0:
            guess = mp.mpf('0.5') + 1j * ts[i]
            try:
                z = mp.findroot(lambda s: mp.dirichlet(s, chi), guess, tol=1e-18)
            except Exception:
                continue
            if abs(mp.re(z) - 0.5) < 1e-4 and abs(mp.im(z)) <= T + 1e-3:
                gam = float(mp.im(z))
                if all(abs(gam - g) > 1e-4 for g in zeros):
                    zeros.append(gam)
    return sorted(zeros)


def pair_sum(zs1, zs2, T, logx):
    A = [g for g in zs1 if abs(g) <= T]
    B = [g for g in zs2 if abs(g) <= T]
    s = 0.0 + 0.0j
    for x in A:
        for y in B:
            d = x - y
            w = 4.0 / (4.0 + d * d)
            s += w * complex(math.cos(logx * d), math.sin(logx * d))
    return s


def main():
    Tmax = 30.0
    Tcuts = [10.0, 20.0, 30.0]
    logxs = [0.0, 10.0, 100.0]
    for q in (5, 7, 11):
        chars = [char_table(q, k) for k in range(q - 1)]
        print(f"\n=== q={q}: {len(chars)} characters (all mod {q}) ===")
        zerolists = []
        for k, chi in enumerate(chars):
            zs = find_zeros_strip(chi, Tmax)
            zerolists.append(zs)
            print(f"  chi#{k}: {len(zs):2d} zeros in |Im|<= {Tmax:.0f}; "
                  f"first={zs[:3]}")
        units = list(range(1, q))
        for T in Tcuts:
            for logx in logxs:
                K = [[pair_sum(zerolists[i], zerolists[j], T, logx)
                      for j in range(len(chars))] for i in range(len(chars))]
                Fvals = []
                for a in units:
                    val = 0.0j
                    for i in range(len(chars)):
                        ci = chars[i][a]
                        for j in range(len(chars)):
                            cj = chars[j][a]
                            val += ci.conjugate() * cj * K[i][j]
                    Fvals.append(val.real)
                mx = max(Fvals)
                avg = sum(Fvals) / len(Fvals)
                print(f"  T={T:4.0f} logx={logx:5.1f}: maxF={mx:11.3f} "
                      f"avg={avg:11.3f} max/avg={mx/avg if avg else 0:6.3f} "
                      f"max/(phi*T)={mx/((q-1)*T):8.4f}")
    print("\n(finite diagnostic only; prime moduli, T<=30, zeros on critical line)")


if __name__ == "__main__":
    main()
