import sys, json, numpy as np, math
sys.path.insert(0, '.')
from hp import *
from math import comb
out = {}
def log(k, v):
    out[k] = v; print(k, '=', v, flush=True)

# ---------- finite {3,7} patches
for c in ('vertex', 'face'):
    P = Patch(3, 7, 5, c); C = compat(P); A, cen = angles(P); N = P.N
    for eta in (0.0, 0.1):
        K = (C.T @ C + eta * P.a**2 * (A.T @ A)).toarray(); lam, V = np.linalg.eigh((K + K.T) / 2)
        om = np.sqrt(np.maximum(lam, 0)); tag = f'37 {c} N{N} eta{eta}'
        log(tag + ' zeros(|lam|<1e-10), softest, lam_max', [int((abs(lam) < 1e-10).sum()), float(om[3]), float(lam[-1])])
        res = {}
        for name, thr in (('0.795', 0.795), ('eps0.0836', math.sqrt(0.0836)), ('fit_p15', 0.997696), ('fit_lo', 0.996455), ('fit_hi', 1.031190)):
            n = int((om < thr).sum()); res[name] = [n, 100 * n / (2 * N)]
        log(tag + ' counts', res)
        if eta == 0.1:
            idx = np.where(om < 0.997696)[0][3:]
            w = (V[0::2, idx]**2 + V[1::2, idx]**2)[P.boundary].sum(axis=0).mean()
            log(tag + ' bw below fitted edge (nonrigid), shell frac', [float(w), float(P.boundary.mean())])

# ---------- local moments on graph balls, with angular springs
E0 = 9.1984
def moments(P, eta, nmax):
    C = compat(P); K = (C.T @ C)
    if eta:
        A, _ = angles(P); K = K + eta * P.a**2 * (A.T @ A)
    K = K.tocsr(); n = 2 * P.N
    v = np.zeros((n, 2)); v[0, 0] = v[1, 1] = 1; w = v.copy(); mu, H = [1.0], [1.0]
    for _ in range(nmax):
        v = K @ v; w = w - (K @ w) / E0
        mu.append((v[0, 0] + v[1, 1]) / 2); H.append((w[0, 0] + w[1, 1]) / 2)
    return np.array(mu), np.array(H)

def fit(mu, H, nmax, weights, nmin=8):
    ns = np.arange(nmin, nmax + 1); F = np.array([H[n-1] / H[n] for n in ns])
    if weights == 'equal':
        var = np.ones(len(ns))
    else:
        logs = np.array([-np.inf] + [math.log(2.65e-7) + 0.55 * (math.log(mu[j]) - j * math.log(E0)) - 2 * math.log(j) for j in range(1, nmax + 1)])
        s = np.exp(logs - logs.max()); var = []
        for i, n in enumerate(ns):
            B = [((-1)**j) * ((comb(n-1, j) if j < n else 0) - F[i] * comb(n, j)) / H[n] * s[j] for j in range(nmax + 1)]
            var.append(sum(b*b for b in B))
        var = np.array(var)
    X = np.vstack([np.ones(len(ns)), 1/ns, 1/ns**2]).T; W = 1 / np.sqrt(var)
    a = np.linalg.lstsq(X * W[:, None], F * W, rcond=None)[0]
    return math.sqrt(E0 * (1 - 1 / a[0]))

P8 = Patch(3, 7, 8, 'vertex', mode='ball'); P9 = Patch(3, 7, 9, 'vertex', mode='ball')
log('ball sizes', [P8.N, P9.N])
tab = {}
for eta in (0.0, 0.01, 0.1):
    mu9, H9 = moments(P9, eta, 16); mu8, H8 = moments(P8, eta, 16)
    agree = [int(n) for n in range(17) if H8[n] != H9[n]]
    log(f'eta{eta} first orders where radius-8 and radius-9 shifted moments differ', agree[:3])
    log(f'eta{eta} max rel diff through 14', float(max(abs(H8[:15] - H9[:15]) / H9[:15])))
    tab[eta] = {(w, n): fit(mu9, H9, n, w) for w in ('profile', 'equal') for n in (14, 15, 16)}
    log(f'eta{eta} fits', {f'{w}{n}': round(v, 6) for (w, n), v in tab[eta].items()})
    log(f'eta{eta} H monotone in (0,1]', bool(np.all(np.diff(H9) < 0) and H9.min() > 0))
for eta in (0.01, 0.1):
    d = [tab[eta][k] - tab[0.0][k] for k in tab[eta]]
    log(f'eta{eta} paired shift range', [round(min(d), 6), round(max(d), 6)])
json.dump(out, open('check3.json', 'w'), indent=1)
