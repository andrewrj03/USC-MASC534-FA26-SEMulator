"""SEM image histogram features, a 1-D CNN classifier, TOPSIS ranking and particle swarm optimisation.

Methods follow Rahul V. M., Balaji V., Narendranath S., "Optimization of wire-EDM process parameters for Ni-Ti-Hf
shape memory alloy through particle swarm optimization and CNN-based SEM-image classification", Results in
Engineering 18, 101141 (2023), https://doi.org/10.1016/j.rineng.2023.101141 :

  * pre-processing (Sec. 2.1): median filter, then mode filter, split into non-overlapping tiles, pixel-intensity
    histogram with intensities rounded to the nearest multiple of 5 (0-255 -> 52 bins), standardisation
    x_std = (x - mean) / sigma;
  * 1-D CNN (Table 2): Conv1D (kernel 5: 52 -> 48) -> Dropout -> MaxPool1D (2: 48 -> 24) -> Flatten -> Dense(30, ReLU)
    -> Dense(n_classes, softmax); categorical cross-entropy, Adam, 75/25 train/test split, early stopping with
    patience 3. Deviation: the paper lists "Flatten 240,000", which would need 10,000 filters on 24 positions; we use
    32 filters (Flatten 768). Implemented in NumPy (no deep-learning framework needed);
  * TOPSIS (Eqs. 3-8): vector normalisation, weights, positive/negative ideal solutions, closeness P = D- / (D- + D+);
  * PSO (Eqs. 1-2): X_{n+1} = X_n + V_{n+1}, V_{n+1} = a V_n + b1 c1 (O1 - X_n) + b2 c2 (O2 - X_n).
"""
from __future__ import annotations

import numpy as np
from scipy import ndimage as ndi

N_BINS = 52          # intensities rounded to multiples of 5: 0, 5, ..., 255


# ----------------------------------------------------------------------------------------- pre-processing
def to_uint8(img, lo_pct=0.5, hi_pct=99.5):
    """Display-scale an image to 8 bits (what the operator saves / what the paper's histograms are taken from)."""
    a = np.asarray(img, float)
    if a.dtype == np.uint8 or (a.min() >= 0 and a.max() <= 255 and np.allclose(a, np.round(a)) and a.max() > 1):
        return np.clip(a, 0, 255).astype(np.uint8)
    if a.max() <= 1.0 and a.min() >= 0.0:
        return (a * 255).round().astype(np.uint8)
    lo, hi = np.percentile(a, [lo_pct, hi_pct])
    return (np.clip((a - lo) / max(hi - lo, 1e-12), 0, 1) * 255).round().astype(np.uint8)


def mode_filter(u8, size=3):
    """Replace each pixel by the most frequent value in its size x size window (paper: mode filter)."""
    try:
        from skimage.filters.rank import modal
        from skimage.morphology import footprint_rectangle
        return modal(u8, footprint_rectangle((size, size)))
    except Exception:                                             # pragma: no cover - fallback
        return ndi.generic_filter(u8, lambda v: np.bincount(v.astype(int)).argmax(), size=size).astype(np.uint8)


def preprocess(img, median_size=3, mode_size=3):
    """Median filter then mode filter (Sec. 2.1, Fig. 3)."""
    u8 = to_uint8(img)
    return mode_filter(ndi.median_filter(u8, size=median_size), mode_size)


def tiles(u8, tile=128):
    """Non-overlapping tiles (the paper splits each image into independent parts)."""
    ny, nx = u8.shape[0] // tile, u8.shape[1] // tile
    return [u8[i * tile:(i + 1) * tile, j * tile:(j + 1) * tile] for i in range(ny) for j in range(nx)]


def histogram_feature(tile_u8):
    """Frequency of pixel intensity rounded to the nearest multiple of 5 (0..255 -> 52 bins), as a fraction."""
    q = np.clip(np.round(tile_u8.astype(float) / 5.0), 0, N_BINS - 1).astype(int)
    h = np.bincount(q.ravel(), minlength=N_BINS).astype(float)
    return h / h.sum()


def image_features(img, tile=128, already_8bit=False):
    """All tile histograms of one image (after median + mode filtering). Returns array (n_tiles, 52)."""
    u8 = preprocess(img if not already_8bit else np.asarray(img, np.uint8))
    return np.array([histogram_feature(t) for t in tiles(u8, tile)])


def standardise(X, mean=None, std=None):
    """x_std = (x - mean) / sigma per histogram (paper); returns (X_std, mean, std) using per-sample statistics."""
    m = X.mean(axis=1, keepdims=True)
    s = X.std(axis=1, keepdims=True) + 1e-12
    return (X - m) / s


def js_distance(p, q):
    """Jensen-Shannon distance between two histograms (0 = identical, 1 = disjoint, base-2 logs)."""
    p = np.asarray(p, float) / max(np.sum(p), 1e-12)
    q = np.asarray(q, float) / max(np.sum(q), 1e-12)
    m = 0.5 * (p + q)

    def kl(a, b):
        nz = a > 0
        return np.sum(a[nz] * np.log2(a[nz] / b[nz]))
    return float(np.sqrt(max(0.5 * kl(p, m) + 0.5 * kl(q, m), 0.0)))


# ----------------------------------------------------------------------------------------- 1-D CNN (NumPy)
class CNN1D:
    """Conv1D(k=5, F filters) -> Dropout -> MaxPool(2) -> Flatten -> Dense(30, ReLU) -> Dense(C, softmax)."""

    def __init__(self, n_in=N_BINS, n_classes=2, filters=32, kernel=5, hidden=30, dropout=0.2, seed=0):
        rng = np.random.default_rng(seed)
        self.k, self.F, self.p = kernel, filters, dropout
        self.L = n_in - kernel + 1                    # 52 -> 48
        self.P = self.L // 2                          # -> 24
        he = lambda fan_in, shape: rng.normal(0, np.sqrt(2.0 / fan_in), shape)
        self.params = dict(Wc=he(kernel, (filters, kernel)), bc=np.zeros(filters),
                           W1=he(filters * self.P, (filters * self.P, hidden)), b1=np.zeros(hidden),
                           W2=he(hidden, (hidden, n_classes)) * 0.5, b2=np.zeros(n_classes))
        self.rng = rng
        self.m = {k: np.zeros_like(v) for k, v in self.params.items()}
        self.v = {k: np.zeros_like(v) for k, v in self.params.items()}
        self.t = 0

    def _forward(self, X, train=False):
        p = self.params
        cols = np.stack([X[:, i:i + self.L] for i in range(self.k)], axis=2)           # (N, L, k)
        z = np.einsum("nlk,fk->nfl", cols, p["Wc"]) + p["bc"][None, :, None]            # (N, F, L)
        a = np.maximum(z, 0)
        mask = (self.rng.random(a.shape) >= self.p) / (1 - self.p) if train and self.p > 0 else None
        ad = a * mask if mask is not None else a
        r = ad[:, :, :self.P * 2].reshape(len(X), self.F, self.P, 2)
        pooled = r.max(axis=3)                                                           # (N, F, P)
        arg = r.argmax(axis=3)
        flat = pooled.reshape(len(X), -1)
        h = flat @ p["W1"] + p["b1"]
        ha = np.maximum(h, 0)
        o = ha @ p["W2"] + p["b2"]
        o = o - o.max(axis=1, keepdims=True)
        prob = np.exp(o)
        prob /= prob.sum(axis=1, keepdims=True)
        return prob, (cols, z, mask, arg, flat, h, ha)

    def predict_proba(self, X):
        return self._forward(np.asarray(X, float))[0]

    def predict(self, X):
        return self.predict_proba(X).argmax(axis=1)

    def _step(self, X, Y, lr):
        p = self.params
        N = len(X)
        prob, (cols, z, mask, arg, flat, h, ha) = self._forward(X, train=True)
        do = (prob - Y) / N
        g = {"W2": ha.T @ do, "b2": do.sum(0)}
        dha = do @ p["W2"].T
        dh = dha * (h > 0)
        g["W1"], g["b1"] = flat.T @ dh, dh.sum(0)
        dpool = (dh @ p["W1"].T).reshape(N, self.F, self.P)
        dr = np.zeros((N, self.F, self.P, 2))
        np.put_along_axis(dr, arg[..., None], dpool[..., None], axis=3)
        dad = np.zeros_like(z)
        dad[:, :, :self.P * 2] = dr.reshape(N, self.F, self.P * 2)
        da = dad * mask if mask is not None else dad
        dz = da * (z > 0)
        g["Wc"] = np.einsum("nfl,nlk->fk", dz, cols)
        g["bc"] = dz.sum(axis=(0, 2))
        self.t += 1
        b1, b2, eps = 0.9, 0.999, 1e-8                                                  # Adam
        for k in p:
            self.m[k] = b1 * self.m[k] + (1 - b1) * g[k]
            self.v[k] = b2 * self.v[k] + (1 - b2) * g[k] ** 2
            mh = self.m[k] / (1 - b1 ** self.t)
            vh = self.v[k] / (1 - b2 ** self.t)
            p[k] -= lr * mh / (np.sqrt(vh) + eps)
        return float(-np.mean(np.sum(Y * np.log(prob + 1e-12), axis=1)))

    def fit(self, X, y, X_val=None, y_val=None, epochs=200, batch=32, lr=1e-3, patience=3):
        """Mini-batch Adam; early stopping when validation accuracy has not improved for `patience` epochs."""
        X = np.asarray(X, float)
        C = self.params["b2"].size
        Y = np.eye(C)[y]
        best, best_p, wait, hist = -1.0, None, 0, []
        for ep in range(epochs):
            idx = self.rng.permutation(len(X))
            loss = np.mean([self._step(X[idx[i:i + batch]], Y[idx[i:i + batch]], lr)
                            for i in range(0, len(X), batch)])
            acc = float(np.mean(self.predict(X_val) == y_val)) if X_val is not None else float(
                np.mean(self.predict(X) == y))
            hist.append((loss, acc))
            if acc > best + 1e-9:
                best, best_p, wait = acc, {k: v.copy() for k, v in self.params.items()}, 0
            else:
                wait += 1
                if wait >= patience and ep >= 10:
                    break
        if best_p is not None:
            self.params = best_p
        return hist


def train_test_split(X, y, test_frac=0.25, seed=0):
    """Stratified 75/25 split (paper)."""
    rng = np.random.default_rng(seed)
    tr, te = [], []
    for c in np.unique(y):
        idx = rng.permutation(np.where(y == c)[0])
        n_te = max(1, int(round(test_frac * len(idx))))
        te += list(idx[:n_te])
        tr += list(idx[n_te:])
    return np.array(tr), np.array(te)


# ----------------------------------------------------------------------------------------- TOPSIS and PSO
def topsis(matrix, weights, benefit):
    """TOPSIS closeness P_i (Eqs. 3-8). matrix: (alternatives, criteria) of positive values; benefit[j] True when
    larger is better (K1) and False when smaller is better (K2)."""
    X = np.asarray(matrix, float)
    w = np.asarray(weights, float) / np.sum(weights)
    R = X / np.sqrt((X ** 2).sum(axis=0, keepdims=True) + 1e-300)                     # Eq. 3
    V = R * w
    b = np.asarray(benefit, bool)
    S_pos = np.where(b, V.max(axis=0), V.min(axis=0))                                  # Eq. 4
    S_neg = np.where(b, V.min(axis=0), V.max(axis=0))                                  # Eq. 5
    D_pos = np.sqrt(((V - S_pos) ** 2).sum(axis=1))                                    # Eq. 6
    D_neg = np.sqrt(((V - S_neg) ** 2).sum(axis=1))                                    # Eq. 7
    return D_neg / (D_neg + D_pos + 1e-300)                                            # Eq. 8


def pso(fun, lower, upper, n_particles=100, iters=1000, a=0.7, b1=1.5, b2=1.5, seed=0, tol=1e-10, patience=60):
    """Minimise fun(x) inside [lower, upper] with particle swarm optimisation (Eqs. 1-2): inertia a, cognitive b1,
    social b2, c1, c2 ~ U(0, 1). Defaults are the common constriction-like values (Gad 2022); the paper quotes
    a = b1 = b2 = 0.01, swarm 100, 1000 iterations. Returns (best x, best f)."""
    rng = np.random.default_rng(seed)
    lo, hi = np.asarray(lower, float), np.asarray(upper, float)
    d = lo.size
    X = rng.uniform(lo, hi, (n_particles, d))
    V = rng.uniform(-(hi - lo), hi - lo, (n_particles, d)) * 0.1
    f = np.array([fun(x) for x in X])
    pb, pf = X.copy(), f.copy()
    g = pb[pf.argmin()].copy()
    gf, stall = pf.min(), 0
    for _ in range(iters):
        c1, c2 = rng.random((n_particles, d)), rng.random((n_particles, d))
        V = a * V + b1 * c1 * (pb - X) + b2 * c2 * (g - X)                              # Eq. 2
        X = np.clip(X + V, lo, hi)                                                      # Eq. 1
        f = np.array([fun(x) for x in X])
        imp = f < pf
        pb[imp], pf[imp] = X[imp], f[imp]
        if pf.min() < gf - tol:
            g, gf, stall = pb[pf.argmin()].copy(), pf.min(), 0
        else:
            stall += 1
            if stall >= patience:
                break
    return g, float(gf)
