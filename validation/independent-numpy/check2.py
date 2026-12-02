import sys, json, numpy as np, math
sys.path.insert(0, '.')
from hp import *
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
        log(tag + ' rankC,E,nl,minSV', [rankC, E, nl, float(s[-1])])
        # selective reinforcement nullities
        if L <= 4:
            res = {}
            for name, mask in (('all', np.ones(len(cen), bool)), ('interior', ~P.boundary[cen]), ('boundary', P.boundary[cen])):
                S = np.vstack([C.toarray(), A.toarray()[mask]]); sv = sl.svdvals(S)
                res[name] = [int(2*N - (sv > t * sv[0]).sum()) for t in (1e-10, 1e-9, 1e-8)]
            log(tag + ' nullities', res)
        sp_ = {}
        for beta in (0.5, 1.0, 1.5, 2.0):
            lam, V = np.linalg.eigh(K_of(P, C, A, cen, eta, beta))
            sp_[beta] = (lam, V)
        lam, V = sp_[1.0]; om = np.sqrt(np.maximum(lam, 0))
        log(tag + ' zero3', [float(x) for x in lam[:4]])
        log(tag + ' min,top,next', [float(om[3]), float(om[3+nl-1]), float(om[3+nl])])
        log(tag + ' plateau', (3+nl) / (2*N))
        res = {}
        for beta in sp_:
            l2, V2 = sp_[beta]; lo, up = windows(l2, nl)
            res[beta] = dict(up_bw=bw(P, V2, up), lo_bw=bw(P, V2, lo), n_up=len(up), n_lo=len(lo), soft_bw=bw(P, V2, np.array([3, 4])),
                             om_min=float(np.sqrt(l2[3])), om_top=float(np.sqrt(l2[3+nl-1])), om_next=float(np.sqrt(l2[3+nl])))
        log(tag + ' beta sweep', res)
        log(tag + ' top rise 0.5->2 %', 100*(res[2.0]['om_top']/res[0.5]['om_top']-1))
        log(tag + ' min change 0.5->2 %', 100*(res[2.0]['om_min']/res[0.5]['om_min']-1))
        # overlaps
        l1, V1 = sp_[1.0]; l2, V2 = sp_[2.0]
        _, up1 = windows(l1, nl); _, up2 = windows(l2, nl)
        ov = lambda X, Y: float(np.linalg.norm(X.T @ Y)**2 / Y.shape[1])
        log(tag + ' overlap up2|up1, up2|lifted1, soft2|soft1', [ov(V1[:, up1], V2[:, up2]), ov(V1[:, 3:3+nl], V2[:, up2]), ov(V1[:, 3:5], V2[:, 3:5])])
        # energy fractions
        Db = (eta * P.a**2 * (A.T @ sp.diags(P.boundary[cen].astype(float)) @ A)).toarray()
        fb = np.einsum('ij,ij->j', V1[:, 3:3+nl], Db @ V1[:, 3:3+nl]) / l1[3:3+nl]
        log(tag + ' soft pair f_b %', float(100 * fb[:2].mean()))
        if L == 3:
            g = multiplets(l1[3:3+nl]); log(tag + ' multiplets', len(g))
            fbm = np.array([fb[x].mean() for x in g]); log(tag + ' fb range', [float(fbm.min()), float(fbm.max())])
            for h in (1e-2, 1e-3, 3e-4):
                lp = np.linalg.eigvalsh(K_of(P, C, A, cen, eta, 1+h))[3:3+nl]; lm = np.linalg.eigvalsh(K_of(P, C, A, cen, eta, 1-h))[3:3+nl]
                S = np.array([(0.5*np.log(lp[x]).mean() - 0.5*np.log(lm[x]).mean()) for x in g]) / (math.log(1+h) - math.log(1-h))
                log(tag + f' sens maxerr h={h}', float(abs(S - fbm/2).max()))
            # eta scaling of min/median/top
            etas = [1e-6, 3e-6, 1e-5, 3e-5, 1e-4, 1e-3]; rows = []
            for e in etas:
                l = np.linalg.eigvalsh(K_of(P, C, A, cen, e))[3:3+nl]; o = np.sqrt(l)
                rows.append([o[0], np.median(o), o[-1], o[(nl-1)//2]])
            rows = np.log(np.array(rows)); sl_ = [float(np.polyfit(np.log(etas), rows[:, k], 1)[0]) for k in range(4)]
            log(tag + ' eta exponents min,median,top,lowermedian', sl_)
            # disorder
            rng = np.random.default_rng(0); dis = {}
            for beta in (0.5, 2.0):
                vals, softs, gaps = [], [], []
                for r in range(12):
                    xi = rng.uniform(-0.3, 0.3, size=len(cen))
                    wt = np.where(P.boundary[cen], beta*(1+xi), 1.0)
                    l, Vd = np.linalg.eigh(K_of(P, C, A, cen, eta, w=wt)); lo, up = windows(l, nl)
                    vals.append(bw(P, Vd, up)); softs.append(bw(P, Vd, np.array([3, 4]))); gaps.append(float(np.sqrt(l[3+nl]) - np.sqrt(l[3+nl-1])))
                dis[beta] = [min(vals), max(vals), min(softs), min(gaps)]
            log(tag + ' disorder (my own 12 random patterns) up_bw min,max, soft min, gap min', dis)

# {8,3} control
for c in ('vertex', 'face'):
    P = Patch(8, 3, 2, c); C, A, cen = build(P); nl = 2*P.N - len(P.edges) - 3; res = {}
    for beta in (0.5, 1.0, 2.0):
        l, V = np.linalg.eigh(K_of(P, C, A, cen, eta, beta)); lo, up = windows(l, nl); res[beta] = bw(P, V, up)
    log(f'83 {c} N{P.N} up_bw', res)
json.dump(out, open('check2.json', 'w'), indent=1)
