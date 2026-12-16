#!/usr/bin/env python3
"""Finite-Dirichlet-character diagnostic for AC2 / strong C2.

Finds zeros on the critical line of real Dirichlet characters mod 8, 12,
24 using mpmath, computes the finite pair-correlation form
    F_{q,a}(T)=sum_{chi1,chi2 mod q} chi1(a)*chi2(a)
               sum_{|g1|,|g2|<=T} 4/(4+(g1-g2)^2),
and reports max_a F_{q,a}(T), average over a, and q-scaling.
Only real characters with all units characters real are used (q=8,12,24
are elementary 2-groups). Finite diagnostic only; no proof of AC2.
"""
import math
import mpmath as mp

mp.mp.dps = 20


def char_array(q, signs):
    """Build real character from images on unit generators (values +-1)."""
    # generators and group lookup per q
    if q == 8:
        gens = [3, 5]
    elif q == 12:
        gens = [5, 7]
    elif q == 24:
        gens = [5, 7, 13]
    else:
        raise ValueError(q)
    # enumerate units and represent as products of generators
    units = [a for a in range(1, q) if math.gcd(a, q) == 1]
    vals = {}
    for mask in range(1 << len(gens)):
        prod = 1
        for i, g in enumerate(gens):
            if (mask >> i) & 1:
                prod = (prod * g) % q
        # character value product of signs for selected gens
        val = 1
        for i in range(len(gens)):
            if (mask >> i) & 1:
                val *= signs[i]
        # prod may duplicate if gens not independent? q=24 gens independent
        vals[prod] = val
    chi = [0] * q
    for u in units:
        chi[u] = vals.get(u, 0)
    return chi


def find_zeros(chi, Tmax, step=0.5, tol=1e-8):
    """Scan |L(1/2+it)| and Newton-refine zeros."""
    t = 1.0
    # collect grid values
    ts = []
    absv = []
    while t <= Tmax:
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
            if abs(mp.im(z) - ts[i]) < step and abs(mp.re(z) - 0.5) < 1e-4:
                gam = float(mp.im(z))
                if gam > 0.5 and all(abs(gam - g) > 1e-4 for g in zeros):
                    zeros.append(gam)
    return sorted(zeros)


def pair_sum(gs1, gs2, T, logx=0.0):
    """Complex sum kernel*x^{i(g1-g2)} over signed zeros (+-gamma)."""
    a = [g for g in gs1 if g <= T]
    b = [g for g in gs2 if g <= T]
    A = a + [-g for g in a]
    B = b + [-g for g in b]
    s = 0.0 + 0.0j
    for x in A:
        for y in B:
            d = x - y
            w = 4.0 / (4.0 + d * d)
            s += w * complex(math.cos(logx * d), math.sin(logx * d))
    return s


def main():
    configs = {
        8: [[1, 1], [1, -1], [-1, 1], [-1, -1]],
        12: [[1, 1], [1, -1], [-1, 1], [-1, -1]],
        24: [[a, b, c] for a in (1, -1) for b in (1, -1) for c in (1, -1)],
    }
    Tmax = 60.0
    Tcuts = [20.0, 40.0, 60.0]
    logxs = [0.0, 10.0, 100.0]
    all_data = {}
    for q, signlist in configs.items():
        chars = [char_array(q, s) for s in signlist]
        print(f"\n=== q={q}: {len(chars)} real characters ===")
        zerolists = []
        for idx, chi in enumerate(chars):
            zs = find_zeros(chi, Tmax)
            zerolists.append(zs)
            print(f"  chi#{idx}: {len(zs)} positive zeros <= {Tmax:.0f}; first5={zs[:5]}")
        units = [a for a in range(1, q) if math.gcd(a, q) == 1]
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
                            val += ci * cj * K[i][j]
                    Fvals.append(val.real)
                mx = max(Fvals)
                avg = sum(Fvals) / len(Fvals)
                print(f"  T={T:4.0f} logx={logx:5.1f}: max_a F={mx:12.4f} "
                      f"avg={avg:12.4f} max/avg={mx/avg if avg else 0:7.3f} "
                      f"max/(phi*T)={mx/(len(units)*T):9.4f}")
                all_data[(q, T, logx)] = (mx, avg, len(chars))
    print("\nScaling across q at T=60, logx=100:")
    for q in configs:
        mx, avg, nc = all_data[(q, Tmax, 100.0)]
        phi = sum(1 for a in range(1, q) if math.gcd(a, q) == 1)
        print(f"  q={q:2d} max={mx:12.4f} max/avg={mx/avg:7.3f} "
              f"max/(phi(q)*T)={mx/(phi*Tmax):8.4f}")
    print("(finite diagnostic only; no proof of AC2/strong C2)")


if __name__ == "__main__":
    main()
