import os
import math
import mpmath as mp
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

mp.mp.dps = 30

plt.rcParams.update({
    "font.family": "serif",
    "font.size": 9.5,
    "axes.titlesize": 10.5,
    "axes.labelsize": 9.5,
    "legend.fontsize": 8.0,
    "xtick.labelsize": 8.5,
    "ytick.labelsize": 8.5,
    "axes.linewidth": 0.8,
    "grid.linewidth": 0.5,
    "grid.alpha": 0.35,
})


def F_dyson(a: int, b: int, beta: float) -> float:
    x = mp.mpf(beta * a) / 2
    y = mp.mpf(beta * b) / 2
    s = x + y
    val = mp.exp(
        mp.loggamma(s + 1) - mp.loggamma(x + 1) - mp.loggamma(y + 1)
        + x * mp.log(x / s) + y * mp.log(y / s)
    )
    return float(val)


def lam_dyson(d: int, beta: float) -> float:
    a = d // 2
    return F_dyson(a, d - a, beta)


def F_asym(a: int, b: int, q: float) -> float:
    qm = mp.mpf(q)
    t = qm * a / ((1 - qm) * b + qm * a)
    i1 = mp.betainc(a, b + 1, 0, t, regularized=True)
    i2 = mp.betainc(a + 1, b, 0, t, regularized=True)
    return float((1 - 2 * qm) + 2 * (qm * i1 - (1 - qm) * i2))


def W_dyson(d: int, beta: float) -> float:
    dm = mp.mpf(d)
    bm = mp.mpf(beta)
    logB = mp.loggamma(bm / 2) + mp.loggamma(bm * (dm - 1) / 2) - mp.loggamma(bm * dm / 2)
    val = (4 * dm / (bm * (dm * dm - 1))) * mp.exp(
        -logB - (bm / 2) * mp.log(dm) + (bm * (dm - 1) / 2) * mp.log(1 - 1 / dm)
    )
    return float(val)


def make_fig1(out_dir: str) -> None:
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.2, 3.85), dpi=300)

    # Panel (a): Parity sawtooth of sqrt(d) * lambda(U_d) and exact interlacing separator
    ds = np.arange(2, 25)
    vals = np.array([math.sqrt(d) * lam_dyson(int(d), 2.0) for d in ds])
    even_mask = (ds % 2 == 0)
    odd_mask = ~even_mask

    d_cont = np.linspace(2.0, 24.5, 400)
    sep_cont = np.sqrt(2.0 * d_cont / (math.pi * (d_cont + 0.5)))
    lim_val = math.sqrt(2.0 / math.pi)

    ax1.plot(ds, vals, color="#555555", lw=1.0, ls="-", zorder=2, alpha=0.75)
    ax1.scatter(ds[even_mask], vals[even_mask], color="#0072B2", s=28, marker="o",
                zorder=4, label=r"Even $d=2m$ (strictly below separator)")
    ax1.scatter(ds[odd_mask], vals[odd_mask], color="#D55E00", s=34, marker="s",
                zorder=4, label=r"Odd $d=2m+1$ (strictly above separator)")
    ax1.plot(d_cont, sep_cont, color="#009E73", lw=1.5, ls="--", zorder=3,
             label=r"Separator $\sqrt{\frac{2d}{\pi(d+1/2)}}$")
    ax1.axhline(lim_val, color="#222222", lw=1.0, ls=":", zorder=1,
                label=r"Limit $\sqrt{2/\pi} \approx 0.7979$")

    ax1.annotate(r"Sawtooth drop" + "\n" + r"$d=3 \to 4$",
                 xy=(3.5, 0.7599), xytext=(5.5, 0.722),
                 arrowprops=dict(arrowstyle="->", color="#444444", lw=0.9),
                 fontsize=8.0, color="#222222")

    ax1.set_xlabel(r"Hilbert-space dimension $d$")
    ax1.set_ylabel(r"Scaled distinguishability $\sqrt{d}\,\lambda(\mathcal{U}_d)$")
    ax1.set_title(r"(a) Exact Parity Interlacing and Odd-to-Even Sawtooth")
    ax1.set_xlim(1.5, 24.5)
    ax1.set_ylim(0.70, 0.808)
    ax1.grid(True)
    ax1.legend(loc="lower right", frameon=True, framealpha=0.95)

    # Panel (b): Dyson-index hierarchy ratios lambda(U_d^(beta)) / lambda(U_d^C)
    ds2 = np.arange(2, 31)
    lam_R = np.array([lam_dyson(int(d), 1.0) for d in ds2])
    lam_C = np.array([lam_dyson(int(d), 2.0) for d in ds2])
    lam_H = np.array([lam_dyson(int(d), 4.0) for d in ds2])

    ax2.plot(ds2, lam_R / lam_C, color="#D55E00", lw=1.4, marker="o", ms=3.5,
             label=r"Real / Complex: $\lambda(\mathcal{U}_d^{\mathbb{R}})/\lambda(\mathcal{U}_d^{\mathbb{C}})$")
    ax2.plot(ds2, np.ones_like(ds2, dtype=float), color="#222222", lw=1.0, ls="-",
             label=r"Complex baseline ($\beta = 2$)")
    ax2.plot(ds2, lam_H / lam_C, color="#0072B2", lw=1.4, marker="s", ms=3.5,
             label=r"Quaternionic / Complex: $\lambda(\mathcal{U}_d^{\mathbb{H}})/\lambda(\mathcal{U}_d^{\mathbb{C}})$")

    ax2.axhline(math.sqrt(2.0), color="#D55E00", lw=1.0, ls=":", alpha=0.85,
                label=r"Asymptotic $\sqrt{2} \approx 1.4142$")
    ax2.axhline(1.0 / math.sqrt(2.0), color="#0072B2", lw=1.0, ls=":", alpha=0.85,
                label=r"Asymptotic $1/\sqrt{2} \approx 0.7071$")

    ax2.set_xlabel(r"Hilbert-space dimension $d$")
    ax2.set_ylabel(r"Ratio $\lambda(\mathcal{U}_d^{\mathbb{F}}) / \lambda(\mathcal{U}_d^{\mathbb{C}})$")
    ax2.set_title(r"(b) Dyson-Index Hierarchy ($\mathbb{R} > \mathbb{C} > \mathbb{H}$)")
    ax2.set_xlim(1.5, 30.5)
    ax2.set_ylim(0.64, 1.49)
    ax2.grid(True)
    ax2.legend(loc="center right", frameon=True, framealpha=0.95, fontsize=7.6)

    fig.tight_layout(w_pad=2.2)
    fig.savefig(os.path.join(out_dir, "fig1_parity_dyson.pdf"), bbox_inches="tight")
    fig.savefig(os.path.join(out_dir, "fig1_parity_dyson.png"), bbox_inches="tight", dpi=300)
    plt.close(fig)


def make_fig2(out_dir: str) -> None:
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.2, 3.85), dpi=300)

    # Panel (a): Asymmetric-prior optimal rank fraction a*(d, q)/d vs theta*(q)
    qs = np.linspace(0.04, 0.495, 250)
    L_mean = (1.0 - 2.0 * qs) / np.log((1.0 - qs) / qs)
    theta_star = (1.0 - qs - L_mean) / (1.0 - 2.0 * qs)

    ax1.plot(qs, theta_star, color="#222222", lw=1.8, zorder=4,
             label=r"Logarithmic-mean limit $\theta^*(q)$")
    ax1.axhline(0.5, color="#888888", lw=1.0, ls=":", label=r"Balanced split $\theta = 1/2$")

    q_pts = [0.05, 0.10, 0.15, 0.20, 0.25, 0.30, 0.35, 0.40, 0.45]
    for d_val, color, marker in [(10, "#E69F00", "^"), (20, "#0072B2", "s"), (50, "#D55E00", "o")]:
        fracs = []
        for q in q_pts:
            best_a = min(range(1, d_val), key=lambda a: F_asym(a, d_val - a, q))
            fracs.append(best_a / d_val)
        ax1.plot(q_pts, fracs, color=color, lw=1.0, ls="--", marker=marker, ms=4.5, alpha=0.9,
                 label=rf"Exact finite $a^*(d,q)/d$ ($d={d_val}$)")

    ax1.set_xlabel(r"Minority prior weight $q \in (0, 1/2)$")
    ax1.set_ylabel(r"Optimal positive-rank fraction $a^*(d, q) / d$")
    ax1.set_title(r"(a) Asymmetric-Prior Rank-Fraction Transition Beyond $a = \lfloor d/2 \rfloor$")
    ax1.set_xlim(0.02, 0.51)
    ax1.set_ylim(0.47, 0.77)
    ax1.grid(True)
    ax1.legend(loc="upper right", frameon=True, framealpha=0.95, fontsize=7.8)

    # Panel (b): Bipartite Werner ratio W_d^(beta) / lambda(U_d^(beta))^2
    ds = np.arange(2, 26)
    ratio_C = np.array([W_dyson(int(d), 2.0) / (lam_dyson(int(d), 2.0) ** 2) for d in ds])
    ratio_R = np.array([W_dyson(int(d), 1.0) / (lam_dyson(int(d), 1.0) ** 2) for d in ds])

    ax2.axhline(1.0, color="#222222", lw=1.1, ls="-", zorder=2,
                label=r"Product threshold $W_d^{(\beta)} = \lambda(\mathcal{U}_d^{(\beta)})^2$")
    ax2.plot(ds, ratio_C, color="#0072B2", lw=1.4, marker="o", ms=3.8, zorder=4,
             label=r"Complex ($\beta=2$): strictly $> 1$ for all $d \geq 2$")
    ax2.plot(ds, ratio_R, color="#D55E00", lw=1.4, marker="s", ms=3.8, zorder=4,
             label=r"Real ($\beta=1$): strictly $< 1$ for all $d \geq 3$")

    ax2.axhline(math.pi / math.e, color="#0072B2", lw=1.0, ls=":", alpha=0.85,
                label=r"Complex limit $\pi/e \approx 1.1557$")
    ax2.axhline(math.sqrt(math.pi / (2.0 * math.e)), color="#D55E00", lw=1.0, ls=":", alpha=0.85,
                label=r"Real limit $\sqrt{\pi/(2e)} \approx 0.7602$")

    ax2.annotate(r"Real crossing" + "\n" + r"$d=2 \to 3$",
                 xy=(2.5, 0.955), xytext=(5.5, 0.91),
                 arrowprops=dict(arrowstyle="->", color="#444444", lw=0.9),
                 fontsize=8.0, color="#222222")

    ax2.set_xlabel(r"Local dimension $d$")
    ax2.set_ylabel(r"Ratio $W_d^{(\beta)} / \lambda(\mathcal{U}_d^{(\beta)})^2$")
    ax2.set_title(r"(b) Bipartite Werner Ratio $W_d^{(\beta)} / \lambda(\mathcal{U}_d^{(\beta)})^2$: Complex vs. Real Crossing")
    ax2.set_xlim(1.5, 25.5)
    ax2.set_ylim(0.71, 1.38)
    ax2.grid(True)
    ax2.legend(loc="upper right", frameon=True, framealpha=0.95, fontsize=7.4)

    fig.tight_layout(w_pad=2.2)
    fig.savefig(os.path.join(out_dir, "fig2_asym_werner.pdf"), bbox_inches="tight")
    fig.savefig(os.path.join(out_dir, "fig2_asym_werner.png"), bbox_inches="tight", dpi=300)
    plt.close(fig)


if __name__ == "__main__":
    out_dir = os.path.join(os.path.dirname(os.path.abspath(__file__)), "figures")
    os.makedirs(out_dir, exist_ok=True)
    make_fig1(out_dir)
    make_fig2(out_dir)
    print("FIGURES_GENERATED_OK")
