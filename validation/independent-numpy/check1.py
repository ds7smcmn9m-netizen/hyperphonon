import sys, json, numpy as np, math
sys.path.insert(0, '.')
from hp import *
out = {}
def log(k, v):
    out[k] = v; print(k, '=', v, flush=True)

# ---- geometry counts
for (p, q, c, Ls) in [(7,3,'vertex',range(1,6)), (7,3,'face',range(1,5)), (3,7,'vertex',range(2,6)), (3,7,'face',range(2,6)), (8,3,'vertex',[2]), (8,3,'face',[2])]:
    for L in Ls:
        P = Patch(p, q, L, c)
        lens = [dist(P.z[i], P.z[j]) for i, j in P.edges]
        log(f'geom {p},{q} {c} L{L}', dict(N=P.N, E=len(P.edges), nb=int(P.boundary.sum()), bfrac=float(P.boundary.mean()),
            lenerr=float(max(abs(np.array(lens) - P.a))), interior_deg_ok=bool(all(P.deg[~P.boundary] == q))))

# ---- derivative sanity: rigid motions annihilated, finite-difference of an angle row
P = Patch(7, 3, 3, 'vertex'); C = compat(P); A, cen = angles(P); Q = rigid(P)
log('rigid residual C,A', [float(abs(C @ Q).max()), float(abs(A @ Q).max())])
P37 = Patch(3, 7, 3, 'vertex'); C37 = compat(P37); A37, _ = angles(P37); Q37 = rigid(P37)
log('rigid residual 37', [float(abs(C37 @ Q37).max()), float(abs(A37 @ Q37).max())])
# finite difference check with geodesic displacement
rng = np.random.default_rng(1); u = rng.normal(size=2 * P.N)
def displaced(P, u, eps):
    zs = []
    for i, z in enumerate(P.z):
        v = complex(u[2*i], u[2*i+1]) * eps
        r = abs(v); zs.append(mob(z, math.tanh(r / 2) * v / r))
    return zs
def lengths_angles(P, zs):
    Ls = np.array([dist(zs[i], zs[j]) for i, j in P.edges]); th = []
    for i in range(P.N):
        nn = sorted(P.nb[i], key=lambda j: cmath.phase(ray(P.z[i], P.z[j])))
        if len(nn) < 2: continue
        for h in range(len(nn)):
            j, k = nn[h], nn[(h+1) % len(nn)]
            t0 = (cmath.phase(ray(P.z[i], P.z[k])) - cmath.phase(ray(P.z[i], P.z[j]))) % TAU
            if abs(t0 - TAU / P.q) > 1e-6: continue
            th.append((cmath.phase(ray(zs[i], zs[k])) - cmath.phase(ray(zs[i], zs[j]))) % TAU)
    return Ls, np.array(th)
eps = 1e-5
Lp, tp = lengths_angles(P, displaced(P, u, eps)); Lm, tm = lengths_angles(P, displaced(P, u, -eps))
log('FD check C', float(abs((Lp - Lm) / (2*eps) - C @ u).max()))
log('FD check A', float(abs((tp - tm) / (2*eps) - A @ u).max()))
json.dump(out, open('check1.json', 'w'), indent=1)
