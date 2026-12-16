#!/usr/bin/env python3
"""Larger uniform finite diagnostic for AC2 over all moduli q<=Qmax.

Generates all Dirichlet characters modulo every q (prime and composite) up
to Qmax, computes zeros on the critical line in |Im s|<=Tmax, and evaluates
    F_{q,a}(x,T)=sum_{chi1,chi2 mod q} bar{chi1(a)} chi2(a) K_{chi1,chi2}
with K built from the Lorentzian pair kernel 4/(4+(g1-g2)^2) and phase
x^{i(g1-g2)}.  Reports max_a, average, max/avg, max/(phi*T), and
character-off-diagonal Frobenius energy.

Composite characters are generated from the decomposition of (Z/q)^x;
conjugate character zero sets are derived by complex conjugation; real
characters use positive-height zeros + mirror.  Zeros are located by
mpmath on Re(s)=1/2.  Finite diagnostic only; no proof of AC2.
"""
import argparse
import itertools
import math
import time

import mpmath as mp
import numpy as np


def factorize(n):
    out = []
    d = 2
    while d * d <= n:
        if n % d == 0:
            a = 0
            while n % d == 0:
                n //= d
                a += 1
            out.append((d, a))
        d += 1 if d == 2 else 2
    if n > 1:
        out.append((n, 1))
    return out


def prime_power_component(p, a):
    """Return (modulus, orders, coord_map) for units mod p^a.

    coord_map[u] is a tuple of coordinates in the listed cyclic factors.
    """
    m = p ** a
    if p == 2 and a == 1:
        return m, [], {1: ()}
    if p == 2 and a == 2:
        return m, [2], {1: (0,), 3: (1,)}
    if p == 2 and a >= 3:
        order = 2 ** (a - 2)
        coords = {}
        x = 1
        for j in range(order):
            # x = 5^j mod 2^a
            coords[x] = (0, j)
            coords[(-x) % m] = (1, j)
            x = (x * 5) % m
        return m, [2, order], coords
    # odd prime power: cyclic unit group
    phi = (p - 1) * (p ** (a - 1))
    # find primitive root mod p^a
    g = None
    for cand in range(2, m):
        if math.gcd(cand, m) != 1:
            continue
        ok = True
        # check order exactly phi by comparing prime divisors
        for r, _ in factorize(phi):
            if pow(cand, phi // r, m) == 1:
                ok = False
                break
        if ok:
            g = cand
            break
    if g is None:
        raise RuntimeError(f"no primitive root mod {m}")
    coords = {}
    x = 1
    for j in range(phi):
        coords[x] = (j,)
        x = (x * g) % m
    return m, [phi], coords


class DirichletGroup:
    def __init__(self, q):
        self.q = q
        parts = [prime_power_component(p, a) for p, a in factorize(q)]
        self.moduli = [p[0] for p in parts]
        self.orders = []
        self.part_slices = []
        off = 0
        for _, orders, _ in parts:
            self.orders.extend(orders)
            self.part_slices.append((off, off + len(orders)))
            off += len(orders)
        self.parts = parts
        self.units = [n for n in range(1, q) if math.gcd(n, q) == 1]
        self.coords = {}
        for n in self.units:
            c = []
            for m, _, cmap in parts:
                c.extend(cmap[n % m])
            self.coords[n] = tuple(c)
        self.keys = list(itertools.product(*[range(o) for o in self.orders])) \
            if self.orders else [()]
        self.key_index = {k: i for i, k in enumerate(self.keys)}
        # conjugation maps k -> -k mod order
        self.conj_index = []
        for k in self.keys:
            kc = tuple((-x) % o for x, o in zip(k, self.orders))
            self.conj_index.append(self.key_index[kc])
        self.tables = [self._table(k) for k in self.keys]
        self.is_real = [
            all(abs(v.imag) < 1e-9 for v in table)
            for table in self.tables
        ]

    def _table(self, key):
        q = self.q
        chi = [0j] * q
        for n in self.units:
            c = self.coords[n]
            ang = 0.0
            for kj, cj, o in zip(key, c, self.orders):
                ang += 2.0 * math.pi * kj * cj / o
            chi[n] = complex(math.cos(ang), math.sin(ang))
        return chi


def find_zeros_side(chi, T, tmin=None, tmax=None, step=0.5, dps=10):
    """Find zeros on Re(s)=1/2 with t in [tmin,tmax]."""
    if tmin is None:
        tmin = -T
    if tmax is None:
        tmax = T
    mp.mp.dps = dps
    ts = []
    absv = []
    t = tmin
    while t <= tmax + 1e-9:
        try:
            v = mp.dirichlet(mp.mpf('0.5') + 1j * mp.mpf(t), chi)
            av = float(abs(v))
        except Exception:
            av = 1e9
        ts.append(t)
        absv.append(av)
        t += step
    zeros = []
    for i in range(1, len(ts) - 1):
        if absv[i] <= absv[i - 1] and absv[i] <= absv[i + 1] and absv[i] < 4.0:
            guess = mp.mpf('0.5') + 1j * mp.mpf(ts[i])
            try:
                z = mp.findroot(lambda s: mp.dirichlet(s, chi), guess,
                                tol=mp.mpf('1e-7'), maxsteps=12)
            except Exception:
                continue
            if abs(mp.re(z) - 0.5) < 1e-3 and tmin - 1e-3 <= mp.im(z) <= tmax + 1e-3:
                gam = float(mp.im(z))
                if all(abs(gam - g) > 1e-4 for g in zeros):
                    zeros.append(gam)
    return sorted(zeros)


def all_zeros(group, T, step=0.5):
    """Compute zeros for all characters, reusing conjugation symmetry."""
    n = len(group.keys)
    zeros = [None] * n
    for i in range(n):
        if zeros[i] is not None:
            continue
        ci = group.conj_index[i]
        chi = group.tables[i]
        if group.is_real[i]:
            pos = find_zeros_side(chi, T, tmin=0.0, tmax=T, step=step)
            zs = sorted(set(pos + [-g for g in pos if abs(g) > 1e-7]))
            zeros[i] = zs
            if ci != i and zeros[ci] is None:
                zeros[ci] = zs
        else:
            zs = find_zeros_side(chi, T, tmin=-T, tmax=T, step=step)
            zeros[i] = zs
            if zeros[ci] is None:
                zeros[ci] = sorted(-g for g in zs)
    return zeros


def pair_matrix(zeros, T, logx):
    n = len(zeros)
    K = np.zeros((n, n), dtype=complex)
    zarr = [np.array([g for g in zs if abs(g) <= T]) for zs in zeros]
    for i in range(n):
        zi = zarr[i]
        if len(zi) == 0:
            continue
        for j in range(n):
            zj = zarr[j]
            if len(zj) == 0:
                continue
            diff = zi[:, None] - zj[None, :]
            w = 4.0 / (4.0 + diff * diff)
            K[i, j] = np.sum(w * np.exp(1j * logx * diff))
    return K


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--Qmax', type=int, default=10)
    ap.add_argument('--Tmax', type=float, default=100.0)
    ap.add_argument('--Tcuts', type=float, nargs='+',
                    default=[25.0, 50.0, 100.0])
    ap.add_argument('--logxs', type=float, nargs='+', default=[10.0, 100.0])
    ap.add_argument('--step', type=float, default=0.5)
    ap.add_argument('--dps', type=int, default=10)
    args = ap.parse_args()

    groups = {}
    zeros = {}
    for q in range(2, args.Qmax + 1):
        t0 = time.time()
        grp = DirichletGroup(q)
        groups[q] = grp
        zeros[q] = all_zeros(grp, args.Tmax, step=args.step)
        print(f"# q={q}: phi={len(grp.keys)} chars, "
              f"total_zeros={sum(len(z) for z in zeros[q])}, "
              f"time={time.time()-t0:.1f}s", flush=True)

    for logx in args.logxs:
        print(f"\n=== logx={logx:g} ===")
        print("q  T   phi  maxF       avg        max/avg  max/(phi*T)  offF2/(T^2 log^2(qT))")
        cum_max = 0.0
        cum_target = 0.0
        for q in range(2, args.Qmax + 1):
            grp = groups[q]
            n = len(grp.keys)
            for T in args.Tcuts:
                K = pair_matrix(zeros[q], T, logx)
                # F_a = sum_{i,j} bar(chi_i(a)) chi_j(a) K_ij
                Fvals = []
                for a in grp.units:
                    vals = np.array([grp.tables[i][a] for i in range(n)])
                    # v^* K v = sum_i conj(v_i) K_ij v_j
                    Fvals.append(float(np.real(np.vdot(vals, K @ vals))))
                mx = max(Fvals)
                avg = sum(Fvals) / len(Fvals)
                off2 = float(np.sum(np.abs(K) ** 2) - np.sum(np.abs(np.diag(K)) ** 2))
                denom = T * T * (math.log(q * T) ** 2) if q * T > 1 else 1.0
                print(f"{q:2d} {T:4.0f} {n:4d} {mx:11.3f} {avg:11.3f} "
                      f"{mx/avg if avg else 0:8.3f} {mx/(n*T):12.5f} "
                      f"{off2/denom:16.5f}")
                if T == args.Tmax:
                    cum_max += mx
                    cum_target += q * T  # rough Q^2 T comparison below
        # q-summary at Tmax using printed phase
        # Recompute raw sum for a cleaner normalized comparison
        sum_max = 0.0
        sum_abs = 0.0
        sum_phiT = 0.0
        for q in range(2, args.Qmax + 1):
            grp = groups[q]
            n = len(grp.keys)
            K = pair_matrix(zeros[q], args.Tmax, logx)
            Fvals = []
            for a in grp.units:
                vals = np.array([grp.tables[i][a] for i in range(n)])
                Fvals.append(float(np.real(np.vdot(vals, K @ vals))))
            sum_max += max(Fvals)
            sum_abs += sum(abs(x) for x in Fvals) / len(Fvals)
            sum_phiT += n * args.Tmax
        Q = args.Qmax
        print(f"summary logx={logx:g} q<= {Q}: sum_max={sum_max:.3f} "
              f"sum_avgabs={sum_abs:.3f} sum_phiT={sum_phiT:.3f} "
              f"sum_max/(Q^2*T)={sum_max/(Q*Q*args.Tmax):.5f} "
              f"sum_avgabs/(Q^2*T)={sum_abs/(Q*Q*args.Tmax):.5f}")
    print("\nAC2 UNIFORM PROBE COMPLETED (finite diagnostic; zeros on Re(s)=1/2)")


if __name__ == '__main__':
    main()
