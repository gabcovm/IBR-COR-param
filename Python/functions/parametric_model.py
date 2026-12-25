"""COR-based frequency-response parameterisation of an individual IBR"""

from pathlib import Path

import numpy as np
import pandas as pd
from scipy.io import savemat
from scipy.spatial import ConvexHull, QhullError
from sklearn.cluster import KMeans
from sklearn.linear_model import LinearRegression
from sklearn.metrics import adjusted_rand_score
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import MinMaxScaler, PolynomialFeatures, StandardScaler


class ParametricModel:
    """Train global and local models using the same spectral COR partition.

    PQV: (n_operating_points, 3), in the order p, q, v
    Y: complex array (n_operating_points, 4, n_frequencies),
       in the order Ydd, Ydq, Yqd, Yqq
    w: angular frequency samples in rad/s

    Features and CORs are identified once, independently of regression order
    COR indices in Python are zero-based
    """

    def __init__(self, PQV, Y, w, tau=1.0):
        self.PQV = np.asarray(PQV, dtype=float)
        self.Y = np.asarray(Y, dtype=complex)
        self.w = np.asarray(w, dtype=float).reshape(-1)
        self.tau = float(tau)
        
        if self.PQV.ndim != 2 or self.PQV.shape[1] != 3:
            raise ValueError("PQV must have shape (N, 3).")
        
        if len(self.PQV) < 2 or self.Y.shape != (len(self.PQV), 4, len(self.w)):
            raise ValueError("Expected at least two operating points and Y of shape (N, 4, len(w)).")
        
        if not len(self.w) or not all(np.isfinite(a).all() for a in (self.PQV, self.Y, self.w)):
            raise ValueError("Inputs must be finite and frequencies non-empty.")
        
        if np.any(self.w <= 0) or np.any(np.diff(self.w) <= 0):
            raise ValueError("w must be positive and strictly increasing.")
        
        if not np.isfinite(self.tau) or self.tau <= 0:
            raise ValueError("tau must be positive.")
        
        self.pqv_min = self.PQV.min(axis=0)
        self.pqv_max = self.PQV.max(axis=0)
        
        if np.any(self.pqv_max == self.pqv_min):
            raise ValueError("All three operating variables must span a nonzero range.")
        
        self.PQV_hull = self.scale_params_for_hull(self.PQV)
        self.n_cors = None
        self.models = {}

    def extract_geometric_features(self):
        """Compute complex alignment and log dominant singular value."""
        # Arrange the four admittance components into 2 x 2 matrices.
        matrices = self.Y.transpose(0, 2, 1).reshape(len(self.PQV), len(self.w), 2, 2)
       
        U, S, Vh = np.linalg.svd(matrices)
        V = Vh.conj().swapaxes(-2, -1)
        
        zplus = np.trace(U.conj().swapaxes(-2, -1) @ V, axis1=-2, axis2=-1) / 2
        self.zplus_re = zplus.real
        self.zplus_im = zplus.imag
        self.logs1 = np.log(np.maximum(S[..., 0], 1e-30))
        
        return zplus, self.logs1

    def _clustering_features(self, wc):
        if not hasattr(self, "logs1"):
            self.extract_geometric_features()
        mask = self.w / (2 * np.pi) < wc
        
        if not mask.any():
            raise ValueError("No frequency samples below wc (Hz)")
        ell = self.logs1[:, mask]
        ell = MinMaxScaler().fit_transform(ell.reshape(-1, 1)).reshape(ell.shape)
        
        # Same block ordering as the original dispersion implementation.
        return np.hstack([ell, self.zplus_re[:, mask], self.zplus_im[:, mask]]), mask

    @staticmethod
    def _subsample_ari(X, ks, n_repeats, fraction, random_state, n_init):
        """Pairwise ARI on shared operating points of independent subsets"""
        rng = np.random.default_rng(random_state)
        n = len(X)
        size = int(fraction * n)
        scores = {}
        
        for k in ks:
            subsets, labels = [], []
            for b in range(n_repeats):
                idx = rng.choice(np.arange(n), size=size, replace=False)
                lb = KMeans(n_clusters=k, random_state=random_state + b,
                            n_init=n_init).fit_predict(X[idx])
                subsets.append(idx)
                labels.append(lb)
            
            aris = []
            
            for i in range(n_repeats):
                for j in range(i + 1, n_repeats):
                    common, ii, jj = np.intersect1d(subsets[i], subsets[j],
                                                       return_indices=True)
                    if len(common) >= 2 * k:
                        aris.append(adjusted_rand_score(labels[i][ii], labels[j][jj]))
            scores[k] = (np.mean(aris), np.std(aris)) if aris else (np.nan, np.nan)
        
        return scores

    def identify_cors(self, wc=500, k_max=10, tau_gain=0.30, ari_threshold=0.90,
                      n_repeats=30, sample_fraction=0.8, random_state=0,
                      n_init=5, fixed_k=None):
        """Select K by penalised balanced dispersion, subject to robustness
        and convex-hull feasibility (Appendix B of the manuscript)

        fixed_k is an optional reproduction override: it tests hull feasibility
        but skips the ARI-based selection, not the spectral clustering itself
        """
        if k_max < 1 or tau_gain < 0 or not -1 <= ari_threshold <= 1:
            raise ValueError("Invalid COR selection parameters.")
        
        if n_repeats < 2 or not 0 < sample_fraction <= 1:
            raise ValueError("Invalid subsampling parameters.")
        
        N = len(self.PQV)
        if fixed_k is not None and not 1 <= fixed_k <= N:
            raise ValueError("fixed_k must lie between 1 and N.")
        
        upper = max(min(k_max, N - 1), fixed_k or 1)
        
        X, mask = self._clustering_features(wc)
        blocks = X.reshape(N, 3, -1)
        
        partitions, hulls, rows = {}, {}, []

        for k in range(1, upper + 1):
            km = KMeans(n_clusters=k, random_state=random_state, n_init=n_init).fit(X)
            labels = km.labels_
            partitions[k] = labels.copy()
            dispersion = np.zeros(3)
            sizes = []
            
            for c in np.unique(labels):
                Fc = blocks[labels == c]
                sizes.append(len(Fc))
                dispersion += np.sum((Fc - Fc.mean(axis=0)) ** 2, axis=(0, 2)) / N

            # A local model must have a full-dimensional operating-space hull
            feasible = len(sizes) == k
            hc = {}
            
            if feasible and k > 1:
                try:
                    hc = {c: ConvexHull(self.PQV_hull[labels == c])
                          for c in range(k)}
                except QhullError:
                    feasible = False
            
            hulls[k] = hc if feasible else {}
            rows.append(dict(k=k, J_ell=dispersion[0],
                             J_z=dispersion[1] + dispersion[2],
                             inertia=km.inertia_, min_cluster_size=min(sizes),
                             hull_feasible=feasible))

        report = pd.DataFrame(rows)
        J = report[["J_ell", "J_z"]].to_numpy()
        
        active = J[0] > 1e-15
        D = np.divide(J, J[0], out=np.full_like(J, np.nan), where=active)
        
        report["D_ell"], report["D_z"] = D.T
        report["D_bal"] = D[:, active].mean(axis=1) if active.any() else 0.0
        report["delta"] = -report.D_bal.diff()
       
        gain2 = max(0., float(report.delta.iloc[1])) if upper > 1 else 0.
        report["penalty"] = tau_gain * gain2 * (report.k - 1)
        report["objective"] = report.D_bal + report.penalty

        # Preserve the original random sampling schedule across candidate K.
        ks = [k for k in range(2, upper + 1) if k < int(sample_fraction * N)]
        ari = self._subsample_ari(X, ks, n_repeats, sample_fraction,
                                 random_state, n_init) if fixed_k is None else {}
        
        report["ari_mean"] = [ari.get(k, (np.nan, np.nan))[0] for k in report.k]
        report["ari_std"] = [ari.get(k, (np.nan, np.nan))[1] for k in report.k]
        report["stable"] = (report.k == 1) | (report.ari_mean >= ari_threshold)
        report["stability_checked"] = report.k.isin(ari)
        report["admissible"] = report.hull_feasible & report.stable
        report["ari_threshold"] = ari_threshold
        report["tau_gain"] = tau_gain
        report["wc_hz"] = wc

        if fixed_k is None:
            idx = report.loc[report.admissible, "objective"].idxmin()
            reason = "minimum penalised balanced dispersion"
        else:
            idx = report.index[report.k == fixed_k][0]
            
            if not report.loc[idx, "hull_feasible"]:
                raise ValueError("Cannot construct hulls for the specified K.")
            reason = "fixed K; ARI constraint not evaluated"

        report["selected"] = False
        report.loc[idx, "selected"] = True
        report["selection_reason"] = reason
        
        self.n_cors = int(report.loc[idx, "k"])
        self.labels = partitions[self.n_cors]
        self.hulls = hulls[self.n_cors]
        self.cor_selection_report = report
        self.feature_mask = mask
       
        self.models.clear()  # refitting is required if the partition changes
        return report

    def fit(self, degree=2):
        """Fit global and COR-local complex admittances at all frequencies

        Degree 1 uses raw PQV; degree 2 standardises PQV before expanding
        the quadratic basis, as in the original MATLAB-compatible models
        """
        if degree not in (1, 2):
            raise ValueError("degree must be 1 or 2.")
        if self.n_cors is None:
            raise RuntimeError("Call identify_cors() before fit().")

        def fit_region(X, Y):
            models = []
            for frame in range(4):
                target = np.hstack([Y[:, frame, :].real, Y[:, frame, :].imag])
                model = LinearRegression() if degree == 1 else make_pipeline(
                    StandardScaler(),
                    PolynomialFeatures(degree=2, include_bias=False),
                    LinearRegression())
                models.append(model.fit(X, target))
            return models

        global_models = fit_region(self.PQV, self.Y)
        local_models = []
        
        if self.n_cors > 1:
            for c in range(self.n_cors):
                idx = self.labels == c
                local_models.append(fit_region(self.PQV[idx], self.Y[idx]))
        self.models[degree] = (global_models, local_models)
        
        return self

    def scale_params_for_hull(self, PQV):
        """Scale using training bounds; do not clip exterior points"""
        return 2 * (np.asarray(PQV) - self.pqv_min) / (self.pqv_max - self.pqv_min) - 1

    def hull_weights(self, PQV, max_nearest_cors=2, tol=1e-10):
        """Unique membership, overlap blending, or nearest-COR blending

        The distance surrogate is the maximum positive normalised facet
        violation, not the Euclidean distance to a convex hull
        """
        if self.n_cors is None:
            raise RuntimeError("CORs have not been identified")
        if max_nearest_cors < 1:
            raise ValueError("max_nearest_cors must be positive")
        if self.n_cors == 1:
            return np.ones(1)
        
        x = self.scale_params_for_hull(np.asarray(PQV).reshape(3))
        
        inside = np.zeros(self.n_cors, dtype=bool)
        distances = np.zeros(self.n_cors)
        
        for c, hull in self.hulls.items():
            A, b = hull.equations[:, :-1], hull.equations[:, -1]
            vals = A @ x + b
            inside[c] = np.all(vals <= tol)
            distances[c] = np.maximum(vals / np.linalg.norm(A, axis=1), 0).max()

        eligible = (np.flatnonzero(inside) if inside.any()
                    else np.argsort(distances, kind="stable")[:max_nearest_cors])
        
        d = distances[eligible]
        weights = np.zeros(self.n_cors)
        weights[eligible] = np.exp(-(d - d.min()) / self.tau)
        
        return weights / weights.sum()

    def predict(self, PQV, degree=2, use_global=False, max_nearest_cors=2):
        """Return (4, nf) for one operating point or (N, 4, nf) for a batch"""
        if degree not in self.models:
            raise RuntimeError(f"Call fit(degree={degree}) before predict().")
        
        X = np.asarray(PQV, dtype=float)
        single = X.ndim == 1
        X = np.atleast_2d(X)
        
        if X.ndim != 2 or X.shape[1] != 3 or not np.isfinite(X).all():
            raise ValueError("Predict expects finite operating points of shape (3,) or (N, 3).")
        
        global_models, local_models = self.models[degree]
        nf = len(self.w)

        def evaluate(models, X):
            blocks = [m.predict(X) for m in models]
            return np.stack([b[:, :nf] + 1j * b[:, nf:] for b in blocks], axis=1)

        if use_global or self.n_cors == 1:
            Y = evaluate(global_models, X)
        else:
            Y = np.zeros((len(X), 4, nf), dtype=complex)
            W = np.array([self.hull_weights(x, max_nearest_cors) for x in X])
            for c, models in enumerate(local_models):
                idx = W[:, c] > 0
                if idx.any():
                    Y[idx] += W[idx, c, None, None] * evaluate(models, X[idx])
        
        return Y[0] if single else Y

    def validate(self, PQV, Y_ref, degree=2, use_global=False, wc=500):
        """Per-frequency and aggregated relative Frobenius errors, in percent"""
        Y_ref = np.asarray(Y_ref, dtype=complex)
        Y_est = self.predict(np.atleast_2d(PQV), degree, use_global)
        
        if Y_ref.shape != Y_est.shape or not np.isfinite(Y_ref).all():
            raise ValueError("Reference admittance has invalid shape or non-finite entries.")
        
        mask = self.w / (2 * np.pi) <= wc
        if not mask.any():
            raise ValueError("No frequencies in the validation range.")
        
        denom = np.linalg.norm(Y_ref[:, :, mask], axis=1)
        if np.any(denom == 0):
            raise ValueError("Relative error is undefined for a zero reference admittance.")
        
        error = 100 * np.linalg.norm((Y_ref - Y_est)[:, :, mask], axis=1) / denom
        aggregated = error.mean(axis=1)
        
        return dict(frequency_hz=self.w[mask] / (2 * np.pi), error=error,
                    aggregated=aggregated, frequency_mean=error.mean(axis=0),
                    frequency_std=error.std(axis=0), mean=aggregated.mean(),
                    p95=np.percentile(aggregated, 95), maximum=aggregated.max())

    def export_coefs(self, path, ibr_mode, ibr_idx, degree=2):
        """Export the original MATLAB 'model' struct, without overwriting it"""
        if degree not in self.models:
            raise RuntimeError(f"Call fit(degree={degree}) before exporting.")
        
        path = Path(path)
        if path.exists():
            raise FileExistsError(f"Refusing to overwrite {path}")
        
        nf = len(self.w)
        global_models, local_models = self.models[degree]

        def pack(models):
            beta, intercept, means, scales = [], [], [], []
        
            for m in models:
                lr = m if degree == 1 else m.named_steps["linearregression"]
                beta.append(lr.coef_[:nf] + 1j * lr.coef_[nf:])
                intercept.append(lr.intercept_[:nf] + 1j * lr.intercept_[nf:])
        
                if degree == 2:
                    sc = m.named_steps["standardscaler"]
                    means.append(sc.mean_)
                    scales.append(sc.scale_)
        
            result = dict(coefs=np.stack(beta), intercepts=np.stack(intercept))
        
            if degree == 2:
                result.update(scaler_mean=np.stack(means), scaler_scale=np.stack(scales))
            return result

        g = pack(global_models)
        g["w"] = self.w
        if degree == 2:
            g["basis"] = "sklearn_polynomial_degree2_no_bias"
        
        export = dict(ibr_mode=ibr_mode, ibr_idx=ibr_idx, n_cors=self.n_cors,
                      labels=self.labels, PQVparams=self.PQV, pqv_min=self.pqv_min,
                      pqv_max=self.pqv_max, global_model=g, local_model={})
        if self.n_cors > 1:
            regions = [pack(m) for m in local_models]
            export["local_model"] = {k: np.stack([r[k] for r in regions]) for k in regions[0]}
            equations = np.empty(self.n_cors, dtype=object)
        
            for c in range(self.n_cors):
                equations[c] = self.hulls[c].equations
            export["hull_equations"] = equations
        
        path.parent.mkdir(parents=True, exist_ok=True)
        
        savemat(path, {"model": export}, do_compression=True)
        
        return path
