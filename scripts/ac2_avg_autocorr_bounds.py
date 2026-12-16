#!/usr/bin/env python3
"""Compare deterministic upper bounds for the averaged autocorrelation S_q.

For cached prime moduli:
  S_q = sum_h |R_h|,
  L1_q = sum_s |A_s|,        S_q <= L1_q^2,
  E_q = sum_s |A_s|^2,        maxdev <= sqrt(E_q),
  B4_q = sqrt((n-1) * mean_a |F_a-A0|^4),  S_q <= B4_q.
Reports normalized bounds by phi(q)^2 T^2 (and E by phi T^2).
Finite diagnostic only; no proof.
"""
import argparse
import math
import pickle
import numpy as np

from ac2_uniform_probe import DirichletGroup
from ac2_primitive_probe import pair_matrix, DEFAULT_ZERO_CACHE


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--qs', type=int, nargs='+',
                    default=[29, 31, 37, 41, 43, 47, 53])
    ap.add_argument('--Tcuts', type=float, nargs='+', default=[25, 50, 75, 100])
    ap.add_argument('--logxs', type=float, nargs='+', default=[25, 100])
    ap.add_argument('--Tmax', type=float, default=110.0)
    ap.add_argument('--step', type=float, default=0.5)
    ap.add_argument('--dps', type=int, default=10)
    ap.add_argument('--cache', default=DEFAULT_ZERO_CACHE)
    args = ap.parse_args()
    with open(args.cache, 'rb') as fh:
        cache = pickle.load(fh)
    groups = {q: DirichletGroup(q) for q in args.qs}
    print("T logx avgS_norm maxS_norm avgL1sq_norm maxL1sq_norm "
          "avgE_norm maxE_norm avgB4_norm maxB4_norm")
    for T in args.Tcuts:
        for logx in args.logxs:
            Ss=[]; Ls=[]; Es=[]; B4s=[]
            for q in args.qs:
                grp=groups[q]; n=len(grp.keys)
                if n != q-1: continue
                key=(q,float(args.Tmax),float(args.step),int(args.dps))
                if key not in cache: continue
                K=pair_matrix(cache[key],T,logx,'sharp')
                A=np.zeros(n,dtype=complex)
                for s in range(1,n):
                    for i in range(n):
                        A[s]+=K[i,(i+s)%n]
                Aseq=A[1:]; m=n-1
                R=[]
                for h in range(1,m):
                    val=0j
                    for j in range(m):
                        val+=Aseq[j]*np.conj(Aseq[(j+h)%m])
                    R.append(val)
                S=sum(abs(x) for x in R)
                L1=sum(abs(x) for x in Aseq)
                E=sum(abs(x)**2 for x in Aseq)
                F=[]
                for a in grp.units:
                    vals=np.array([grp.tables[i][a] for i in range(n)])
                    F.append(complex(np.vdot(vals,K@vals)))
                F=np.array(F); A0=complex(np.sum(np.diag(K)))
                M4=float(np.mean(np.abs(F-A0)**4))
                B4=math.sqrt(m*M4) if M4>0 else 0.0
                den2=(n*T)**2
                denE=n*T*T
                Ss.append(S/den2); Ls.append(L1**2/den2)
                Es.append(E/denE); B4s.append(B4/den2)
            print(f"{T:4.0f} {logx:4.0f} {np.mean(Ss):9.4f} {np.max(Ss):9.4f} "
                  f"{np.mean(Ls):12.4f} {np.max(Ls):12.4f} "
                  f"{np.mean(Es):9.4f} {np.max(Es):9.4f} "
                  f"{np.mean(B4s):10.4f} {np.max(B4s):10.4f}")


if __name__ == '__main__':
    main()
