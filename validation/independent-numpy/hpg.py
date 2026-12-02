"""Independent re-implementation (Python/NumPy) of the intrinsic hyperbolic spring model.
Written from the manuscript's Methods text only; not derived from Hyperphonon's code."""
import numpy as np, cmath, math
import scipy.sparse as sp

TAU = 2 * math.pi

FLAT = False
def mob(z, w):            # translate w by the isometry taking 0 -> z
    if FLAT: return z + w
    return (w + z) / (1 + z.conjugate() * w)

def ray(z, w):            # unit tangent at z pointing to w (orthonormal frame)
    t = (w - z) if FLAT else (w - z) / (1 - z.conjugate() * w)
    return t / abs(t)

def dist(z, w):
    if FLAT: return abs(z - w)
    return 2 * math.atanh(abs((z - w) / (1 - z.conjugate() * w)))

class Patch:
    def __init__(self, p, q, layers, center='vertex', mode='faces'):
        self.p, self.q, self.L = p, q, layers
        global FLAT
        FLAT = ((p - 2) * (q - 2) == 4); self.flat = FLAT
        if FLAT: self.a = 1.0; self.rho = 1.0
        else:
            self.a = 2 * math.acosh(math.cos(math.pi / p) / math.sin(math.pi / q)); self.rho = math.tanh(self.a / 2)
        self.z, self.ref, self.layer, self.cells = [], [], [], {}
        self.tol = 1e-9
        if center == 'vertex':
            self._get(0j, 1 + 0j, 0)
        else:
            if FLAT: r = self.a / (2 * math.sin(math.pi / p))
            else: r = math.tanh(math.acosh(1 / (math.tan(math.pi / p) * math.tan(math.pi / q))) / 2)
            seed = [r * cmath.exp(1j * TAU * k / p) for k in range(p)]
            for k in range(p):
                self._get(seed[k], ray(seed[k], seed[k - 1]), 0)
        start, end = 0, len(self.z)
        for lay in range(1, layers + 1):
            for i in range(start, end):
                if mode == 'faces' and p != 3:
                    self._faces_around(i, lay)
                else:
                    for k in range(q):
                        self._nbr(i, k, lay)
            start, end = end, len(self.z)
        self.N = len(self.z)
        self._edges()

    def _key(self, w):
        return (round(w.real / self.tol), round(w.imag / self.tol))

    def _find(self, w):
        kx, ky = self._key(w)
        for dx in (-1, 0, 1):
            for dy in (-1, 0, 1):
                j = self.cells.get((kx + dx, ky + dy))
                if j is not None and abs(self.z[j] - w) < 2 * self.tol:
                    return j
        return None

    def _get(self, w, ref, lay):
        j = self._find(w)
        if j is not None:
            return j
        assert FLAT or 1 - abs(w) > 1e-6, 'resolution'
        self.cells[self._key(w)] = len(self.z)
        self.z.append(w); self.ref.append(ref); self.layer.append(lay)
        return len(self.z) - 1

    def _nbr_pos(self, i, k):
        d = self.ref[i] * cmath.exp(1j * TAU * k / self.q)
        return mob(self.z[i], self.rho * d)

    def _nbr(self, i, k, lay):
        w = self._nbr_pos(i, k)
        return self._get(w, ray(w, self.z[i]), lay)

    def _faces_around(self, i, lay):
        rot = cmath.exp(-1j * TAU / self.q)
        for k in range(self.q):
            prev, w = self.z[i], self._nbr_pos(i, k)
            self._get(w, ray(w, prev), lay)
            for _ in range(self.p - 2):
                d = ray(w, prev) * rot
                prev, w = w, mob(w, self.rho * d)
                self._get(w, ray(w, prev), lay)

    def _edges(self):
        E = set()
        for i in range(self.N):
            for k in range(self.q):
                j = self._find(self._nbr_pos(i, k))
                if j is not None:
                    E.add((min(i, j), max(i, j)))
        self.edges = sorted(E)
        self.nb = [[] for _ in range(self.N)]
        for i, j in self.edges:
            self.nb[i].append(j); self.nb[j].append(i)
        self.boundary = np.array([l == self.L for l in self.layer])
        self.deg = np.array([len(x) for x in self.nb])


def bond_row(P, i, j):
    a, b = ray(P.z[i], P.z[j]), ray(P.z[j], P.z[i])
    return {2*i: -a.real, 2*i+1: -a.imag, 2*j: -b.real, 2*j+1: -b.imag}

def compat(P):
    r, c, v = [], [], []
    for n, (i, j) in enumerate(P.edges):
        for col, val in bond_row(P, i, j).items():
            r.append(n); c.append(col); v.append(val)
    return sp.csr_matrix((v, (r, c)), shape=(len(P.edges), 2 * P.N))

def angles(P):
    """One row per elementary sector (opening 2*pi/q) with both bonds present.
    Returns sparse A (in radians) and the centre vertex of each row."""
    r, c, v, centre = [], [], [], []
    n = 0
    for i in range(P.N):
        nn = sorted(P.nb[i], key=lambda j: cmath.phase(ray(P.z[i], P.z[j])))
        if len(nn) < 2:
            continue
        for h in range(len(nn)):
            j, k = nn[h], nn[(h + 1) % len(nn)]
            turn = (cmath.phase(ray(P.z[i], P.z[k])) - cmath.phase(ray(P.z[i], P.z[j]))) % TAU
            if abs(turn - TAU / P.q) > 1e-6:
                continue
            a, b, d = dist(P.z[i], P.z[j]), dist(P.z[i], P.z[k]), dist(P.z[j], P.z[k])
            th = turn
            if FLAT:
                da = (math.cos(th) / a - 1 / b) / math.sin(th); db = (math.cos(th) / b - 1 / a) / math.sin(th); dd = d / (a * b * math.sin(th))
            else:
                da = (math.cos(th) / math.tanh(a) - 1 / math.tanh(b)) / math.sin(th)
                db = (math.cos(th) / math.tanh(b) - 1 / math.tanh(a)) / math.sin(th)
                dd = math.sinh(d) / (math.sinh(a) * math.sinh(b) * math.sin(th))
            row = {}
            for (x, y, w) in ((i, j, da), (i, k, db), (j, k, dd)):
                for col, val in bond_row(P, x, y).items():
                    row[col] = row.get(col, 0.0) + w * val
            for col, val in row.items():
                r.append(n); c.append(col); v.append(val)
            centre.append(i); n += 1
    return sp.csr_matrix((v, (r, c)), shape=(n, 2 * P.N)), np.array(centre)

def rigid(P):
    """Three Killing fields of the disk in the orthonormal frame."""
    z = np.array(P.z)
    if P.flat: lam = np.ones(len(z)); fields = [1j * z, np.ones(len(z), complex), 1j * np.ones(len(z), complex)]
    else:
        lam = 2 / (1 - abs(z) ** 2); fields = [1j * z, (1 - z ** 2) / 2, 1j * (1 + z ** 2) / 2]
    Q = np.zeros((2 * P.N, 3))
    for m, f in enumerate(fields):
        Q[0::2, m] = (lam * f).real; Q[1::2, m] = (lam * f).imag
    return np.linalg.qr(Q)[0]
