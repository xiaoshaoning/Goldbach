#!/usr/bin/env python3
"""Primitive-conductor cached AC2 probe with sharp/Fejer/Gauss windows.

All Dirichlet characters modulo q<=Qmax are generated, reduced to their
unique primitive inducing character (same critical-line zeros; nonprimitive
Euler factors have zeros only on Re(s)=0), and zeros are computed once per
primitive conductor.  Conjugate characters reuse negated zeros; real
characters scan nonnegative heights only.  Supports parallel zero searching
via multiprocessing.

Evaluates F_{q,a}(x,T) for all characters mod q using the Lorentzian kernel
and window kinds:
  sharp: 1_{|g|<=T}
  fejer: max(0, 1-|g|/T)
  gauss: exp(-(g/T)^2)
over T cuts and logx values.  The default zero cache is the repo-root
`data/ac2_zeros_cache.pkl` (gitignored).  Finite numerical diagnostic only.
"""
import argparse
import math
import os
import time
from concurrent.futures import ProcessPoolExecutor, as_completed

import numpy as np

from ac2_uniform_probe import (DirichletGroup, factorize,
                               find_zeros_side)

DEFAULT_ZERO_CACHE = os.path.abspath(os.path.join(
    os.path.dirname(__file__), '..', 'data', 'ac2_zeros_cache.pkl'))


def _zero_task(args):
    tag, chi, tmin, tmax, step, dps = args
    zs = find_zeros_side(chi, tmax, tmin=tmin, tmax=tmax,
                         step=step, dps=dps)
    return tag, zs


def round_table(table):
    return tuple((round(v.real, 8), round(v.imag, 8)) for v in table)


def unround_table(t):
    return [complex(a, b) for a, b in t]


def primitive_descriptor(group, idx):
    """Return (prim_id, primitive_table) for character idx of group."""
    key = group.keys[idx]
    q = group.q
    fac = factorize(q)
    f = 1
    locs = []
    off = 0
    for (p, a), (m, orders, coords) in zip(fac, group.parts):
        kp = key[off:off + len(orders)]
        off += len(orders)
        units = [u for u in range(1, m) if math.gcd(u, p) == 1]

        def val(u):
            c = coords[u]
            ang = 0.0
            for kj, cj, o in zip(kp, c, orders):
                ang += 2.0 * math.pi * kj * cj / o
            return complex(math.cos(ang), math.sin(ang))

        chosen = None
        for b in range(a + 1):
            mb = p ** b if b > 0 else 1
            vals = {}
            ok = True
            for u in units:
                r = (u % mb) if mb > 1 else 1
                v = val(u)
                if r in vals:
                    if abs(v - vals[r]) > 1e-7:
                        ok = False
                        break
                else:
                    vals[r] = v
            if ok:
                chosen = (mb, vals)
                break
        if chosen is None:
            raise RuntimeError("primitive conductor not found")
        mb, vals = chosen
        f *= mb
        locs.append((mb, vals))

    if f == 1:
        table = [1.0 + 0.0j]
    else:
        table = [0j] * f
        for n in range(1, f):
            if math.gcd(n, f) == 1:
                v = 1.0 + 0.0j
                for mb, vals in locs:
                    if mb > 1:
                        v *= vals[n % mb]
                table[n] = v
    return (f, round_table(table)), table


def build_primitive_cache(groups):
    prim_tables = {}
    char_prim = {}
    for q, grp in groups.items():
        ids = []
        for i in range(len(grp.keys)):
            pid, table = primitive_descriptor(grp, i)
            if pid not in prim_tables:
                prim_tables[pid] = table
            ids.append(pid)
        char_prim[q] = ids
    # add conjugates if somehow absent
    for pid in list(prim_tables):
        f, rt = pid
        crt = tuple((a, -b) for a, b in rt)
        cid = (f, crt)
        if cid not in prim_tables:
            prim_tables[cid] = unround_table(crt)
    return prim_tables, char_prim


def compute_primitive_zeros(prim_tables, Tmax, step, dps, workers):
    ids = sorted(prim_tables.keys(), key=lambda x: (x[0], x[1]))
    id_set = set(ids)
    results = {}
    tasks = []
    scheduled = set()
    for pid in ids:
        if pid in results or pid in scheduled:
            continue
        f, rt = pid
        is_real = all(abs(b) < 1e-8 for a, b in rt)
        chi = prim_tables[pid]
        if is_real:
            tasks.append(('real', pid, chi, 0.0, Tmax, step, dps))
            scheduled.add(pid)
            # conj is same pid for real
        else:
            cid = (f, tuple((a, -b) for a, b in rt))
            tasks.append(('complex', pid, chi, -Tmax, Tmax, step, dps))
            scheduled.add(pid)
            if cid in id_set:
                scheduled.add(cid)

    def unpack(t):
        tag, pid, chi, tmin, tmax, st, dp = t
        return tag, pid, chi, tmin, tmax, st, dp

    t0 = time.time()
    with ProcessPoolExecutor(max_workers=workers) as ex:
        futs = {}
        for t in tasks:
            tag, pid, chi, tmin, tmax, st, dp = t
            fut = ex.submit(_zero_task, (pid, chi, tmin, tmax, st, dp))
            futs[fut] = (tag, pid)
        done = 0
        for fut in as_completed(futs):
            tag, pid = futs[fut]
            _, zs = fut.result()
            f, rt = pid
            if tag == 'real':
                results[pid] = sorted(set(zs + [-g for g in zs if abs(g) > 1e-7]))
            else:
                results[pid] = sorted(zs)
                cid = (f, tuple((a, -b) for a, b in rt))
                results[cid] = sorted(-g for g in zs)
            done += 1
            if done % 5 == 0 or done == len(tasks):
                print(f"# primitive zero tasks {done}/{len(tasks)} "
                      f"elapsed={time.time()-t0:.1f}s", flush=True)
    return results


def window(g, T, kind):
    ag = abs(g)
    if kind == 'sharp':
        return 1.0 if ag <= T else 0.0
    if kind == 'fejer':
        return max(0.0, 1.0 - ag / T)
    if kind == 'gauss':
        return math.exp(-(ag / T) ** 2)
    raise ValueError(kind)


def pair_matrix(zeros, T, logx, kind):
    n = len(zeros)
    K = np.zeros((n, n), dtype=complex)
    zarr = [np.array(zs, dtype=float) for zs in zeros]
    warr = [np.array([window(g, T, kind) for g in zs], dtype=float)
            for zs in zarr]
    for i in range(n):
        zi = zarr[i]
        wi = warr[i]
        if len(zi) == 0:
            continue
        for j in range(n):
            zj = zarr[j]
            wj = warr[j]
            if len(zj) == 0:
                continue
            diff = zi[:, None] - zj[None, :]
            w = 4.0 / (4.0 + diff * diff)
            ww = w * (wi[:, None] * wj[None, :])
            K[i, j] = np.sum(ww * np.exp(1j * logx * diff))
    return K


def char_zeros(grp, prim_ids, prim_zeros):
    return [prim_zeros[pid] for pid in prim_ids]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--Qmax', type=int, default=12)
    ap.add_argument('--Tmax', type=float, default=100.0)
    ap.add_argument('--Tcuts', type=float, nargs='+', default=[25, 50, 100])
    ap.add_argument('--logxs', type=float, nargs='+', default=[10, 100])
    ap.add_argument('--windows', nargs='+',
                    default=['sharp', 'fejer', 'gauss'])
    ap.add_argument('--step', type=float, default=0.5)
    ap.add_argument('--dps', type=int, default=10)
    ap.add_argument('--workers', type=int, default=min(8, os.cpu_count() or 1))
    args = ap.parse_args()

    groups = {q: DirichletGroup(q) for q in range(2, args.Qmax + 1)}
    prim_tables, char_prim = build_primitive_cache(groups)
    print(f"# groups q=2..{args.Qmax}: total chars="
          f"{sum(len(g.keys) for g in groups.values())}, "
          f"unique primitive chars={len(prim_tables)}", flush=True)
    t0 = time.time()
    prim_zeros = compute_primitive_zeros(prim_tables, args.Tmax,
                                         args.step, args.dps, args.workers)
    print(f"# primitive zero computation time={time.time()-t0:.1f}s", flush=True)

    for kind in args.windows:
        for logx in args.logxs:
            print(f"\n=== window={kind} logx={logx:g} ===")
            print("q  T   phi  maxF       avg        max/avg  max/(phi*T)  offF2/(T^2 log^2(qT))")
            for q in range(2, args.Qmax + 1):
                grp = groups[q]
                n = len(grp.keys)
                zeros_q = char_zeros(grp, char_prim[q], prim_zeros)
                for T in args.Tcuts:
                    K = pair_matrix(zeros_q, T, logx, kind)
                    Fvals = []
                    for a in grp.units:
                        vals = np.array([grp.tables[i][a] for i in range(n)])
                        Fvals.append(float(np.real(np.vdot(vals, K @ vals))))
                    mx = max(Fvals)
                    avg = sum(Fvals) / len(Fvals)
                    off2 = float(np.sum(np.abs(K) ** 2)
                                 - np.sum(np.abs(np.diag(K)) ** 2))
                    denom = T * T * (math.log(q * T) ** 2) if q * T > 1 else 1.0
                    print(f"{q:2d} {T:4.0f} {n:4d} {mx:11.3f} {avg:11.3f} "
                          f"{mx/avg if avg else 0:8.3f} {mx/(n*T):12.5f} "
                          f"{off2/denom:16.5f}")
            # q-summary at each T cut: only compute sum_max/sum_avgabs
            for T in args.Tcuts:
                sum_max = 0.0
                sum_avg = 0.0
                for q in range(2, args.Qmax + 1):
                    grp = groups[q]
                    n = len(grp.keys)
                    zeros_q = char_zeros(grp, char_prim[q], prim_zeros)
                    K = pair_matrix(zeros_q, T, logx, kind)
                    Fvals = []
                    for a in grp.units:
                        vals = np.array([grp.tables[i][a] for i in range(n)])
                        Fvals.append(float(np.real(np.vdot(vals, K @ vals))))
                    sum_max += max(Fvals)
                    sum_avg += sum(abs(x) for x in Fvals) / len(Fvals)
                Q = args.Qmax
                print(f"summary window={kind} logx={logx:g} T={T:g} q<={Q}: "
                      f"sum_max={sum_max:.3f} sum_avgabs={sum_avg:.3f} "
                      f"sum_max/(Q^2*T)={sum_max/(Q*Q*T):.5f}")
    print("\nAC2 PRIMITIVE PROBE COMPLETED (finite diagnostic; zeros on Re(s)=1/2)")


if __name__ == '__main__':
    main()
