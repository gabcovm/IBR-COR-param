"""Compact diagnostic visualisations for the reproducibility example"""

import numpy as np
import matplotlib.pyplot as plt


def plot_results(model, validation, tag, output):
    fig = plt.figure(figsize=(10, 7), layout="constrained")
    ax = fig.add_subplot(2, 2, 1, projection="3d")
    for c in range(model.n_cors):
        X = model.PQV[model.labels == c]
        ax.scatter(*X.T, s=12, label=f"COR {c + 1}")
    ax.set(xlabel="p (p.u.)", ylabel="q (p.u.)", zlabel="v (p.u.)")
    ax.legend(fontsize=8)

    ax = fig.add_subplot(2, 2, 2)
    r = model.cor_selection_report
    for col, label in [("D_ell", "Amplification"), ("D_z", "Alignment"),
                       ("D_bal", "Balanced"), ("objective", "Penalised")]:
        ax.plot(r.k, r[col], ".-", label=label)
    ax.axvline(model.n_cors, ls=":", color="gray")
    ax.set(xlabel="Number of CORs", ylabel="Residual dispersion / objective", xticks=r.k)
    ax.legend(fontsize=8)
    ax.grid(alpha=.15)

    for i, degree in enumerate((1, 2)):
        ax = fig.add_subplot(2, 2, i + 3)
        for scope, color in (("Local", "#008c8c"), ("Global", "#c69a00")):
            v = validation[degree, scope]
            f, mu, sd = v["frequency_hz"], v["frequency_mean"], v["frequency_std"]
            ax.semilogx(f, mu, color=color, label=scope)
            ax.fill_between(f, np.maximum(mu - sd, 0), mu + sd, color=color, alpha=.15)
        ax.set(xlabel="Frequency (Hz)", ylabel="Reconstruction error (%)",
               title=("Linear" if degree == 1 else "Quadratic"))
        ax.grid(alpha=.15)
        ax.legend(fontsize=8)
    fig.suptitle(tag.upper())
    fig.savefig(output, dpi=180)
    plt.close(fig)
