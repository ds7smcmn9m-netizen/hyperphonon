"""Optional, independent NumPy/SciPy benchmark; leaves Python Hyperphonon untouched.

Run Node prepare-2026-patches.mjs first. Input is geometry produced by the exact
website generator with a higher Node-only memory limit. Website limit is 420.
"""
import argparse
import csv
import json
import math
import time
from pathlib import Path

import numpy as np
from scipy.sparse import coo_matrix, eye
from scipy.sparse.linalg import splu
from scipy.stats import t as student_t


def stiffness(g):
    """Independent sparse intrinsic central-force assembly; k=m=1, eta=0."""
    z = np.array([complex(*v) for v in g['z']])
    edges = np.array(g['edges'], dtype=int)
    i, j = edges.T
    def direction(a, b):
        v = (b-a)/(1-np.conj(a)*b)
        return v/np.abs(v)
    a, b = -direction(z[i], z[j]), -direction(z[j], z[i])
    vals = np.column_stack([a.real, a.imag, b.real, b.imag])
    cols = np.column_stack([2*i, 2*i+1, 2*j, 2*j+1])
    C = coo_matrix((vals.ravel(), (np.repeat(np.arange(len(edges)), 4), cols.ravel())),
                   shape=(len(edges), 2*len(z))).tocsr()
    return (C.T@C).tocsc()


def inertia(K, threshold):
    """Count eigenvalues below threshold from symmetric, unpivoted LDL inertia.

    Require matching row/column permutations: otherwise diagonal-U signs alone
    do not certify inertia. Check two-sided thresholds and dense small matrices.
    """
    lu = splu(K-threshold*eye(K.shape[0],format='csc'),
              permc_spec='MMD_AT_PLUS_A', diag_pivot_thresh=0,
              options={'SymmetricMode': True, 'Equil': False})
    if not np.array_equal(lu.perm_r, lu.perm_c):
        raise ArithmeticError('Factorization pivoted asymmetrically; inertia unavailable.')
    pivots = lu.U.diagonal()
    if np.any(pivots == 0):
        raise ArithmeticError('Zero pivot at counting threshold.')
    return int(np.sum(pivots < 0))


def moments(K, g, nmax=18, e0=9.1984):
    seeds = [0] if g['center'] == 'vertex' else list(range(g['p']))
    columns = [2*i+d for i in seeds for d in [0,1]]
    u = np.zeros((K.shape[0], len(columns)))
    u[columns, np.arange(len(columns))] = 1
    raw, h = [1.0], [1.0]
    v, w = u.copy(), u.copy()
    for n in range(1,nmax+1):
        v = K@v
        w = w-K@w/e0
        raw.append(float(np.mean(v[columns, np.arange(len(columns))])))
        h.append(float(np.mean(w[columns, np.arange(len(columns))])))
    return np.array(raw), np.array(h)


def fit(raw,h,e0,relative=False):
    n = np.arange(8,16)
    F = h[n-1]/h[n]
    X = np.column_stack([np.ones(len(n)),1/n,1/n**2])
    sigma = np.ones(len(n))
    if relative:
        # A relative-error weighting sensitivity check. The common scale cancels.
        # It is not a calibrated error model for the paper's unpublished inputs.
        errs = raw.copy(); errs[0] = 0
        for k,nn in enumerate(n):
            gradient=np.array([((math.comb(nn-1,j)/(-e0)**j if j<nn else 0)-F[k]*math.comb(nn,j)/(-e0)**j)/h[nn] for j in range(nn+1)])
            sigma[k]=np.sqrt(np.sum((gradient*errs[:nn+1])**2))
        sigma /= np.min(sigma)
    A, y = X/sigma[:,None], F/sigma
    coeff = np.linalg.lstsq(A,y,rcond=None)[0]
    if coeff[0] < 1:
        coeff = np.r_[1,np.linalg.lstsq(A[:,1:],y-A[:,0],rcond=None)[0]]
    residual = y-A@coeff
    dof = len(n)-len(coeff)
    covariance = np.linalg.inv(A.T@A)*(residual@residual)/dof
    delta = e0*(1-1/coeff[0]); omega = np.sqrt(max(0,delta))
    # Conditional polynomial fit interval, not an infinite-volume edge bound.
    delta_half = student_t.ppf(.995,dof)*np.sqrt(covariance[0,0])*e0/coeff[0]**2
    omega_half = delta_half/(2*omega) if omega else None
    return dict(weighting='relative_raw_moment' if relative else 'equal', E0=e0,
                coefficients=coeff.tolist(),gap_energy=float(delta),gap_over_E0=float(delta/e0),
                omega=float(omega),conditional_omega_ci99_half=float(omega_half) if omega_half else None)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('patches', type=Path)
    parser.add_argument('--out', type=Path, required=True)
    args = parser.parse_args(); args.out.mkdir(parents=True,exist_ok=True)
    started = time.time(); cases = json.loads(args.patches.read_text())
    counts, moment_rows, fits, moment_map = [], [], [], {}
    for item in cases:
        center, layers, g = item['center'], item['layers'], item['patch']
        K = stiffness(g); N = len(g['z']); row = dict(center=center,layers=layers,N=N,bonds=len(g['edges']),dof=2*N,crossings=g['crossingCount'])
        dense = np.linalg.eigvalsh(K.toarray()) if N <= 400 else None
        for label,threshold in [('source_energy_0_0836',.0836),('paper_frequency_0_795',.795**2)]:
            lo, hi = inertia(K,threshold-1e-9), inertia(K,threshold+1e-9)
            assert lo == hi, 'A spectral threshold needs finer bracketing.'
            if dense is not None: assert lo == np.sum(dense < threshold)
            row[label+'_count'] = lo
            row[label+'_fraction'] = lo/(2*N)
            row[label+'_nonrigid_count'] = lo-3
            row[label+'_nonrigid_fraction_same_dof'] = (lo-3)/(2*N)
            row[label+'_nonrigid_fraction_nonrigid_dof'] = (lo-3)/(2*N-3)
        if dense is not None:
            row['numerical_zeros_1e_9'] = int(np.sum(np.abs(dense)<1e-9))
            assert row['numerical_zeros_1e_9'] == 3
        counts.append(row)
        if layers in [7,8]:
            raw,h = moments(K,g)
            moment_map[(center,layers)] = (raw,h)
            for n,(mu,hn) in enumerate(zip(raw,h)):
                moment_rows.append(dict(center=center,layers=layers,n=n,raw_moment=mu,shifted_moment=hn,F=1 if n==0 else h[n-1]/hn))
            for relative in [False,True]:fits.append(dict(center=center,layers=layers,**fit(raw,h,9.1984,relative)))
        print(center,layers,N,row['source_energy_0_0836_fraction'],row['paper_frequency_0_795_fraction'],flush=True)
    comparisons={}
    for center in ['vertex','face']:
        mu7,h7=moment_map[(center,7)];mu8,h8=moment_map[(center,8)]
        comparisons[center+'_L7_vs_L8_safe_through14_relative_raw']=float(np.max(np.abs(mu7[:15]-mu8[:15])/np.maximum(1,abs(mu8[:15]))))
        comparisons[center+'_L7_vs_L8_order15_relative_raw']=float(abs(mu7[15]-mu8[15])/abs(mu8[15]))
    mua,ha=moment_map[('vertex',8)];mub,hb=moment_map[('face',8)]
    comparisons['vertex_vs_face_L8_through15_relative_raw']=float(np.max(abs(mua[:16]-mub[:16])/np.maximum(1,abs(mua[:16]))))
    comparisons['vertex_vs_face_L8_through15_absolute_shifted']=float(np.max(abs(ha[:16]-hb[:16])))
    result=dict(paper=dict(doi='10.1103/bwkk-3l92',frequency_gap=.795,frequency_gap_half_width=.004,reported_mode_fraction_range=[.05,.06],E0=9.1984,fit_orders=[8,15],fit_degree=2),
                parameters=dict(p=3,q=7,eta=0,k=1,mass=1,boundary='free',convention='ball',counting_tolerance=1e-9),
                counts=counts,fits=fits,moment_comparisons=comparisons,elapsed_seconds=time.time()-started,numpy=np.__version__)
    (args.out/'comparison-2026.json').write_text(json.dumps(result,indent=2))
    for name,rows in [('mode-fractions.csv',counts),('local-moments.csv',moment_rows),('bulk-fits.csv',fits)]:
        keys=list(dict.fromkeys(k for row in rows for k in row))
        with (args.out/name).open('w',newline='') as f:
            writer=csv.DictWriter(f,fieldnames=keys);writer.writeheader();writer.writerows(rows)
    print(json.dumps(comparisons,indent=2));print('fits',json.dumps(fits,indent=2))


if __name__ == '__main__':
    main()
