#!/usr/bin/env python3
"""Short-height (q >> T) diagnostic for AC2 proxies.

Uses cached zeros to evaluate q=29..53 at T=5,10,15,20,35,50 and
logx=25,100: reports normalized E_q, S_q, maxdev, max_s|A_s|/(T log(qT)),
and max_s D_s/T^2.  Tests uniform q/T regime relevant to T>=x^eps.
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
    ap.add_argument('--Tcuts', type=float, nargs='+',
                    default=[5, 10, 15, 20, 35, 50])
    ap.add_argument('--logxs', type=float, nargs='+', default=[25, 100])
    ap.add_argument('--Tmax', type=float, default=110.0)
    ap.add_argument('--step', type=float, default=0.5)
    ap.add_argument('--dps', type=int, default=10)
    ap.add_argument('--cache', default=DEFAULT_ZERO_CACHE)
    args = ap.parse_args()
    with open(args.cache, 'rb') as fh:
        cache = pickle.load(fh)
    groups = {q: DirichletGroup(q) for q in args.qs}
    print("T logx avgE_norm maxE_norm avgS_norm maxS_norm "
          "avgMax_norm maxMax_norm maxAs_Tlog maxDs_T2")
    for T in args.Tcuts:
        for logx in args.logxs:
            En=[]; Sn=[]; Mn=[]; As=[]; Ds=[]
            for q in args.qs:
                grp=groups[q]; n=len(grp.keys)
                if n != q-1: continue
                key=(q,float(args.Tmax),float(args.step),int(args.dps))
                if key not in cache: continue
                K=pair_matrix(cache[key],T,logx,'sharp')
                A=np.zeros(n,dtype=complex)
                Ds_tot=[]
                for s in range(1,n):
                    for i in range(n):
                        A[s]+=K[i,(i+s)%n]
                    Ds_tot.append(max(abs(K[i,(i+s)%n])**2 for i in range(n)))
                # A_s
                F=[]
                for a in grp.units:
                    vals=np.array([grp.tables[i][a] for i in range(n)])
                    F.append(complex(np.vdot(vals,K@vals)))
                F=np.array(F); A0=complex(np.sum(np.diag(K)))
                dev=np.abs(F-A0)
                E=float(np.mean(dev**2))/(n*T*T)
                # S
                Aseq=A[1:]; m=n-1; Ssum=0.
                for h in range(1,m):
                    R=0j
                    for j in range(m): R+=Aseq[j]*np.conj(Aseq[(j+h)%m])
                    Ssum+=abs(R)
                S=Ssum/(n*T*n*T)
                # Ds max sum_i|K|²/T²
                Dsmax=0.
                for s in range(1,n):
                    dsum=sum(abs(K[i,(i+s)%n])**2 for i in range(n))
                    Dsmax=max(Dsmax,dsum/(T*T))
                Asmax=max(abs(A[1:]))/(T*math.log(q*T))
                En.append(E); Sn.append(S); Mn.append(float(np.max(dev))/(n*T))
                As.append(Asmax); Ds.append(Dsmax)
            print(f"{T:4.0f} {logx:4.0f} {np.mean(En):9.4f} {np.max(En):9.4f} "
                  f"{np.mean(Sn):9.4f} {np.max(Sn):9.4f} "
                  f"{np.mean(Mn):9.4f} {np.max(Mn):9.4f} "
                  f"{max(As):9.4f} {max(Ds):9.4f}")


if __name__ == '__main__':
    main()
