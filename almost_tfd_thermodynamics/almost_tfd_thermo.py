"""Thermodynamics of the coupled-Hamiltonian ground state ("almost-TFD" state).

For two copies of the mixed-field Ising chain (open boundaries),
    H_0 = Jz sum_i Z_i Z_{i+1} + hx sum_i X_i + hz sum_i Z_i ,
the script finds the ground state |psi(c)> of the coupled Hamiltonian
    H = H_L + H_R* + c sum_i [(X_iL - X_iR)^2 + (Z_iL - Z_iR)^2]
(no penalty term; H_0 is real, so H_R* = H_R) by sparse Lanczos, for a sweep of
couplings c. For each c it records, from rho_L = Tr_R |psi><psi|:
    E          <H_L>
    Var        Var(H_L)
    Cov        <H_L H_R> - <H_L><H_R>
    S_ent      entanglement entropy S(rho_L)
    beta_star  the beta that maximises the fidelity with the exact TFD_beta
    fid        that maximal fidelity
    trace_dist trace distance between rho_L and the Gibbs state at beta_star
together with the spectrum of H_0, so the exact Gibbs energy and entropy can be
computed for comparison.

These are the inputs to the thermodynamic reconstruction in the paper: for an
exact TFD, Var_beta(H) = -dE/dbeta, so beta(c) follows from d beta = -dE / Var
along the c sweep (anchored at large c by the high-temperature expansion
E ~ -beta Var, S ~ N ln 2 - beta^2 Var / 2), and S(c) = S_anchor + int beta dE.
Using Cov(H_L, H_R) in place of Var(H_L) gives a second estimate; the two agree
for an exact TFD.

Usage:
    python almost_tfd_thermo.py N {chaotic,tfim} [--outdir DIR]

    chaotic: (Jz, hx, hz) = (1, 1, 0.5)   integrable: tfim, (1, 1, 0)

Writes DIR/raw_<model>_N<N>.json (default DIR is the current directory).
The coupled system has 2N qubits, so N = 10 works with a 2^20-dimensional state
and takes much longer than N = 6 or 8. Requires NumPy and SciPy.
"""
import argparse
import json
import os
import time

import numpy as np
from scipy.sparse.linalg import LinearOperator, eigsh

MODELS = {'chaotic': (1.0, 1.0, 0.5), 'tfim': (1.0, 1.0, 0.0)}


def build_coupled(N, Jz, hx, hz, c):
    """Coupled Hamiltonian on 2N qubits (left = qubits 0..N-1, right = N..2N-1)."""
    n = 2 * N
    dim = 1 << n
    idx = np.arange(dim, dtype=np.int64)
    z = [(1 - 2 * ((idx >> q) & 1)).astype(np.float64) for q in range(n)]
    diag = np.zeros(dim)
    for side in (0, N):
        for i in range(N - 1):
            diag += Jz * z[side + i] * z[side + i + 1]
        for i in range(N):
            diag += hz * z[side + i]
    # c[(X-X)^2 + (Z-Z)^2] = c[4 - 2 XX - 2 ZZ] per site
    for i in range(N):
        diag += c * (4.0 - 2.0 * z[i] * z[N + i])
    flips = []
    for side in (0, N):
        for i in range(N):
            flips.append((idx ^ (1 << (side + i)), hx))
    for i in range(N):
        flips.append((idx ^ ((1 << i) | (1 << (N + i))), -2.0 * c))
    del z

    def mv(v):
        v = v.ravel()
        y = diag * v
        for perm, a in flips:
            if a != 0.0:
                y += a * v[perm]
        return y

    return LinearOperator((dim, dim), matvec=mv, dtype=np.float64)


def dense_chain(N, Jz, hx, hz):
    """Dense single-chain Hamiltonian H_0 (2^N x 2^N)."""
    d = 1 << N
    idx = np.arange(d)
    z = [(1 - 2 * ((idx >> q) & 1)).astype(float) for q in range(N)]
    H = np.zeros((d, d))
    diag = sum(Jz * z[i] * z[i + 1] for i in range(N - 1)) + sum(hz * z[i] for i in range(N))
    H[idx, idx] = diag
    for i in range(N):
        H[idx, idx ^ (1 << i)] += hx
    return H


def run(N, Jz, hx, hz, cs, label):
    t0 = time.time()
    H0 = dense_chain(N, Jz, hx, hz)
    ev, V = np.linalg.eigh(H0)
    d = 1 << N
    H0sq = H0 @ H0
    out = dict(label=label, N=N, Jz=Jz, hx=hx, hz=hz, c=[], E=[], Var=[], Cov=[],
               S_ent=[], beta_star=[], fid=[], trace_dist=[])
    v0 = None
    betas_scan = np.linspace(0, 12, 1201)
    for c in cs:
        Hop = build_coupled(N, Jz, hx, hz, c)
        _, vec = eigsh(Hop, k=1, which='SA', v0=v0, tol=1e-10)
        psi = vec[:, 0]
        v0 = psi                     # warm start for the next c
        M = psi.reshape(d, d)        # M[r, l]
        rho = M.T @ M                # rho_L[l, l']
        E = np.trace(rho @ H0)
        Var = np.trace(rho @ H0sq) - E**2
        HRM = H0 @ M @ H0.T          # (H_R x H_L) acting on M[r, l]
        Cov = np.sum(M * HRM) - E**2  # E_R = E_L by symmetry
        p = np.linalg.eigvalsh(rho)
        p = p[p > 1e-15]
        Sent = -np.sum(p * np.log(p))
        # fidelity with TFD_beta: M_TFD = V diag(e^{-beta e/2}) V^T / sqrt(Z)
        Mv = V.T @ M @ V             # energy basis, [n_r, n_l]
        diagM = np.diag(Mv)
        fids = []
        for b in betas_scan:
            wts = np.exp(-b * (ev - ev[0]) / 2)
            fids.append((np.dot(wts, diagM))**2 / np.sum(wts**2))
        fids = np.array(fids)
        k = int(np.argmax(fids))
        bstar = betas_scan[k]
        wts = np.exp(-bstar * (ev - ev[0]))
        wts /= wts.sum()
        gibbs = (V * wts) @ V.T
        td = 0.5 * np.sum(np.abs(np.linalg.eigvalsh(rho - gibbs)))
        for key, val in (('c', c), ('E', E), ('Var', Var), ('Cov', Cov), ('S_ent', Sent),
                         ('beta_star', bstar), ('fid', fids[k]), ('trace_dist', td)):
            out[key].append(float(val))
        print(f"{label} N={N} c={c:8.4f} E/N={E/N:+.4f} Var/N={Var/N:.4f} Cov/Var={Cov/Var:.4f} "
              f"b*={bstar:.2f} F={fids[k]:.4f} D={td:.4f} ({time.time()-t0:.0f}s)", flush=True)
    out['spectrum'] = ev.tolist()
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('N', type=int, help='spins per chain')
    ap.add_argument('model', choices=sorted(MODELS), help='chaotic (hz=0.5) or tfim (hz=0)')
    ap.add_argument('--outdir', default='.', help='output directory (default: current directory)')
    args = ap.parse_args()
    cs = np.geomspace(30, 0.05, 45)
    res = run(args.N, *MODELS[args.model], cs, args.model)
    os.makedirs(args.outdir, exist_ok=True)
    path = os.path.join(args.outdir, f'raw_{args.model}_N{args.N}.json')
    with open(path, 'w') as f:
        json.dump(res, f)
    print(f'wrote {path}')


if __name__ == '__main__':
    main()
