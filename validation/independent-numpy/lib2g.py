import sys, json, numpy as np, math
sys.path.insert(0, '.')
from hpg import *
import scipy.linalg as sl
out = {}
def log(k, v):
    out[k] = v; print(k, '=', v, flush=True)

def build(P):
    C = compat(P); A, cen = angles(P)
    return C, A, cen

def K_of(P, C, A, cen, eta, beta=1.0, w=None):
    wt = np.where(P.boundary[cen], beta, 1.0) if w is None else w
    K = (C.T @ C + eta * P.a**2 * (A.T @ sp.diags(wt) @ A)).toarray()
    return (K + K.T) / 2

def windows(lam, nl, tol=1e-10):
    lo0, hi0 = 3, 3 + nl          # lifted indices [3, 3+nl)
    cnt = math.ceil(nl / 10)
    lo_end = lo0 + cnt
    while lo_end < hi0 and abs(lam[lo_end] - lam[lo_end - 1]) < tol: lo_end += 1
    up_start = hi0 - cnt
    while up_start > lo0 and abs(lam[up_start] - lam[up_start - 1]) < tol: up_start -= 1
    return np.arange(lo0, lo_end), np.arange(up_start, hi0)

def bw(P, V, idx):
    w = V[0::2, idx]**2 + V[1::2, idx]**2
    return float(w[P.boundary].sum(axis=0).mean())

def multiplets(lam, tol=1e-10):
    groups, cur = [], [0]
    for i in range(1, len(lam)):
        if abs(lam[i] - lam[i-1]) < tol: cur.append(i)
        else: groups.append(cur); cur = [i]
    groups.append(cur); return groups

eta = 1e-4
store = {}
for c, Ls in (('vertex', [3, 4, 5]), ('face', [3, 4])):
    for L in Ls:
        P = Patch(7, 3, L, c); C, A, cen = build(P); N, E = P.N, len(P.edges)
        s = sl.svdvals(C.toarray()); rankC = int((s > 1e-10 * s[0]).sum())
        nl = 2*N - E - 3
        tag = f'73 {c} L{L} N{N}'
