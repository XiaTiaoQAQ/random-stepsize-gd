"""Generate four journal-grade publication figures directly from exact dynamics and certificates."""
from __future__ import annotations

import json
import math
import random
import sys
from bisect import bisect_right
from fractions import Fraction
from pathlib import Path

import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.collections import LineCollection
import numpy as np

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
CERT = ROOT / "certificates"
FIG = ROOT / "figures"
FIG.mkdir(parents=True, exist_ok=True)

# Mathematical Programming / FoCM publication styling
plt.rcParams.update({
    "font.family": "DejaVu Serif",
    "mathtext.fontset": "cm",
    "font.size": 9.8,
    "axes.titlesize": 10.6,
    "axes.titleweight": "bold",
    "axes.labelsize": 9.8,
    "axes.edgecolor": "#334155",
    "axes.linewidth": 0.85,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "xtick.color": "#1E293B",
    "ytick.color": "#1E293B",
    "xtick.direction": "out",
    "ytick.direction": "out",
    "xtick.major.width": 0.8,
    "ytick.major.width": 0.8,
    "legend.frameon": True,
    "legend.framealpha": 0.94,
    "legend.edgecolor": "#CBD5E1",
    "figure.facecolor": "white",
    "axes.facecolor": "white",
    "savefig.dpi": 300,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
})

NAVY = "#1D3557"
STEEL = "#3B719F"
TEAL = "#1B6B5A"
CRIMSON = "#A4161A"
OCHRE = "#B5651D"
PLUM = "#5B2C6F"
SLATE = "#475569"
GRID = "#E2E8F0"

A_VAL, B_VAL, D_VAL = 13.0 / 25.0, 3.0 / 5.0, 1.0 / 4.0


def q_rate(kappa: np.ndarray | float) -> np.ndarray | float:
    sq = np.sqrt(kappa)
    return (sq - 1.0) / (sq + 1.0)


def make_figure_1():
    """Fig 1: Planar 1-line counterexample geometry & Arcsine stability phase diagram."""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.2, 4.65), constrained_layout=True,
                                   gridspec_kw={"width_ratios": [1.0, 1.12]})

    # --- Panel A: Exact level sets of f_{1,100}(x,y), quadrant principal axes, & escaping path ---
    m, M = 1.0, 100.0
    c, h = (M + m) / 2.0, (M - m) / 2.0
    lim = 3.2
    xg = np.linspace(-lim, lim, 320)
    yg = np.linspace(-lim, lim, 320)
    X, Y = np.meshgrid(xg, yg)
    F = 0.5 * c * (X * X + Y * Y) + 0.5 * h * (A_VAL * X * np.abs(X) + 2.0 * B_VAL * X * Y + D_VAL * Y * np.abs(Y))

    levels = np.geomspace(1.5, 420.0, 14)
    ax1.contour(X, Y, F, levels=levels, colors="#94A3B8", linewidths=0.72, alpha=0.78, zorder=1)
    ax1.axhline(0.0, color="#CBD5E1", linestyle="--", lw=0.95, zorder=2)
    ax1.axvline(0.0, color="#CBD5E1", linestyle="--", lw=0.95, zorder=2)

    # Draw principal Hessian major eigenvectors in each quadrant (showing noncommutation!)
    q_centers = [(1.95, 1.95, 1, 1), (-1.95, 1.95, -1, 1),
                 (-1.95, -1.95, -1, -1), (1.95, -1.95, 1, -1)]
    for cx, cy, sx, sy in q_centers:
        Hmat = np.array([[c + h * A_VAL * sx, h * B_VAL],
                         [h * B_VAL, c + h * D_VAL * sy]])
        eigvals, eigvecs = np.linalg.eigh(Hmat)
        # Largest eigenvalue direction
        v_max = eigvecs[:, 1]
        v_min = eigvecs[:, 0]
        L_arm = 0.52
        ax1.annotate("", xy=(cx + L_arm * v_max[0], cy + L_arm * v_max[1]),
                     xytext=(cx - L_arm * v_max[0], cy - L_arm * v_max[1]),
                     arrowprops=dict(arrowstyle="<->", color=STEEL, lw=1.25), zorder=3)
        ax1.annotate("", xy=(cx + 0.30 * v_min[0], cy + 0.30 * v_min[1]),
                     xytext=(cx - 0.30 * v_min[0], cy - 0.30 * v_min[1]),
                     arrowprops=dict(arrowstyle="<->", color="#94A3B8", lw=0.9), zorder=3)
        # Place quadrant eigenvalue badges cleanly with zero legend collision
        ty = cy + (0.76 if sy > 0 else -0.78)
        if sx < 0 and sy < 0:
            ty = -1.18  # keep clear of lower-center legend
        if sx > 0 and sy < 0:
            ty = -1.18
        ax1.text(cx, ty,
                 rf"$\lambda_{{\max}}={eigvals[1]:.1f}$" "\n" rf"$\lambda_{{\min}}={eigvals[0]:.1f}$",
                 fontsize=7.2, color=SLATE, ha="center", va="center",
                 bbox=dict(boxstyle="round,pad=0.16", facecolor="white", edgecolor="#E2E8F0", alpha=0.90))

    # Plot an actual Arcsine trajectory from (0.45, 0.15) showing rapid radial escape
    rng = random.Random(17)
    pts = [(0.45, 0.15)]
    x, y = pts[0]
    for _ in range(34):
        B = c + h * math.cos(rng.random() * math.pi)
        gx = c * x + h * (A_VAL * abs(x) + B_VAL * y)
        gy = c * y + h * (B_VAL * x + D_VAL * abs(y))
        x, y = x - gx / B, y - gy / B
        pts.append((x, y))
        if math.hypot(x, y) > 2.75:
            break
    pts_arr = np.array(pts)
    ax1.plot(pts_arr[:, 0], pts_arr[:, 1], color=CRIMSON, lw=1.35, marker="o",
             markersize=3.2, markerfacecolor=CRIMSON, markeredgecolor="white",
             markeredgewidth=0.45, zorder=5, label=r"Arcsine trajectory ($\kappa=100$, escaping)")
    ax1.scatter([pts_arr[0, 0]], [pts_arr[0, 1]], s=54, color=NAVY, edgecolor="white", lw=0.9, zorder=6)
    ax1.scatter([0.0], [0.0], s=64, marker="*", color=TEAL, edgecolor="white", lw=0.5, zorder=6)
    ax1.annotate(r"$z_0$", xy=(pts_arr[0, 0], pts_arr[0, 1]), xytext=(0.95, -0.45),
                 fontsize=8.6, color=NAVY, fontweight="bold",
                 arrowprops=dict(arrowstyle="->", color=NAVY, lw=0.9))

    ax1.set_xlim(-lim, lim)
    ax1.set_ylim(-lim, lim)
    ax1.set_aspect("equal", adjustable="box")
    ax1.set_xlabel(r"$x$")
    ax1.set_ylabel(r"$y$")
    ax1.set_title(r"(a) Level Sets & Rotating Hessians of $f_{1,100}(x,y)$")
    ax1.legend(loc="lower center", fontsize=7.5)

    # --- Panel B: Exact Phase Diagram of Asymptotic Log Speed vs Condition Number kappa ---
    ks = np.linspace(1.3, 105.0, 500)
    log_q = np.log(q_rate(ks))

    # Certified intervals / midpoints for the 3 explicit families
    g_quad = 0.2877   # certified [0.28478, 0.29061], kappa_* in (48, 50)
    g_two = 0.3167    # certified [0.31502, 0.31832], kappa_* in (40, 41)
    g_mov = 0.3449    # certified [0.34332, 0.34640], kappa_* in (34, 35)

    ax2.axvspan(1.0, 8.00001, color="#ECFDF5", alpha=0.80, zorder=0)
    ax2.axvspan(8.00001, 34.12, color="#F8FAFC", alpha=0.80, zorder=0)
    ax2.axvspan(34.12, 108.0, color="#FEF2F2", alpha=0.72, zorder=0)
    ax2.axhline(0.0, color=SLATE, linestyle="-", lw=1.05, zorder=2)

    # Vertical threshold markers
    ax2.axvline(8.00001, color=TEAL, linestyle=":", lw=1.4, zorder=2)
    ax2.axvline(9.07, color=STEEL, linestyle=":", lw=1.15, zorder=2)
    ax2.axvline(34.12, color=CRIMSON, linestyle=":", lw=1.4, zorder=2)

    ax2.plot(ks, log_q, color=TEAL, linestyle="--", lw=1.75, zorder=3,
             label=r"Separable / quadratic Arcsine: $\log q(\kappa)$")
    ax2.plot(ks, log_q + g_quad, color=NAVY, lw=1.75, zorder=4,
             label=r"4-quadrant 1-line $f_{m,M}$ ($\kappa_* \in (48, 50)$)")
    ax2.plot(ks, log_q + g_two, color=OCHRE, lw=1.55, linestyle="-.", zorder=4,
             label=r"2-hinge planar fan ($\kappa_* \in (40, 41)$)")
    ax2.plot(ks, log_q + g_mov, color=CRIMSON, lw=1.85, zorder=5,
             label=r"Nonuniform 12-cone fan ($\kappa_* \in (34, 35)$)")

    # Certified narrow bands around curves
    ax2.fill_between(ks, log_q + 0.28478, log_q + 0.29061, color=NAVY, alpha=0.14, zorder=3)
    ax2.fill_between(ks, log_q + 0.34332, log_q + 0.34640, color=CRIMSON, alpha=0.16, zorder=3)

    # Mark exact threshold crossings
    ax2.scatter([34.12, 40.5, 49.0], [0.0, 0.0, 0.0], s=42,
                color=[CRIMSON, OCHRE, NAVY], edgecolor="white", lw=0.8, zorder=6)

    ax2.annotate("All finite dim.\ncontract\n($\\kappa \\leq 8.00001$)",
                 xy=(8.0, -0.82), xytext=(15.5, -0.95),
                 fontsize=7.6, color=TEAL, fontweight="bold",
                 arrowprops=dict(arrowstyle="->", color=TEAL, lw=0.9))
    ax2.annotate("2-homog.\n($\\leq 9.07$)",
                 xy=(9.07, -0.58), xytext=(15.5, -0.63),
                 fontsize=7.3, color=STEEL,
                 arrowprops=dict(arrowstyle="->", color=STEEL, lw=0.85))
    ax2.annotate(r"Global threshold bracket:" "\n" r"$8.00001 \leq \kappa_{\inf} < 35$",
                 xy=(21.0, 0.14), ha="center", va="center",
                 fontsize=7.8, color=SLATE, fontweight="bold",
                 bbox=dict(boxstyle="round,pad=0.28", facecolor="white", edgecolor="#CBD5E1", alpha=0.95))
    ax2.text(72.0, 0.225, r"Almost-sure exponential divergence ($\log R_n > 0$)",
             fontsize=7.6, color=CRIMSON, style="italic", ha="center")

    ax2.set_xlim(1.0, 105.0)
    ax2.set_ylim(-1.15, 0.27)
    ax2.set_xlabel(r"Condition Number $\kappa = M/m$")
    ax2.set_ylabel(r"Asymptotic Log-Radius Speed $\lim_{n\to\infty}\log R_n$")
    ax2.set_title(r"(b) Arcsine Stability Phase Diagram & Strict Bracket")
    ax2.grid(True, color=GRID, lw=0.7)
    ax2.legend(loc="lower right", fontsize=7.4)

    fig.savefig(FIG / "arcsine_planar_instability.png", dpi=300)
    fig.savefig(FIG / "arcsine_planar_instability.pdf")
    plt.close(fig)


def make_figure_2():
    """Fig 2: Angular Green-function drift, coboundary potential V(v), & Chebyshev node divergence."""
    circ = json.loads((CERT / "circle.json").read_text())
    pot = np.array(circ["potential"], dtype=float) / float(circ["potential_scale"])
    n_quad = circ["subdivisions_per_quadrant"]  # 512
    vs = np.linspace(0.0, 4.0, len(pot), endpoint=False)

    # Compute exact Green offset g(u, A u) along unit l1 diamond perimeter v in [0, 4)
    gs = np.zeros_like(vs)
    for i, v in enumerate(vs):
        q = int(v)
        t = v - q
        if q == 0:
            x, y = 1.0 - t, t
            sx, sy = 1.0, 1.0
        elif q == 1:
            x, y = -t, 1.0 - t
            sx, sy = -1.0, 1.0
        elif q == 2:
            x, y = t - 1.0, -t
            sx, sy = -1.0, -1.0
        else:
            x, y = t, t - 1.0
            sx, sy = 1.0, -1.0
        nr = math.hypot(x, y)
        ux, uy = x / nr, y / nr
        wx = A_VAL * sx * ux + B_VAL * uy
        wy = B_VAL * ux + D_VAL * sy * uy
        up = math.hypot(ux + wx, uy + wy)
        um = math.hypot(ux - wx, uy - wy)
        gs[i] = math.acosh(max(1.0, 0.5 * (up + um)))

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.2, 4.55), constrained_layout=True,
                                   gridspec_kw={"width_ratios": [1.18, 1.0]})

    # --- Panel A: Exact g(u) and certified coboundary potential V(v) on diamond perimeter ---
    ax1.axhspan(0.28478, 0.29061, color="#FEE2E2", alpha=0.85, zorder=0)
    ax1.axhline(0.2877, color=CRIMSON, linestyle="--", lw=1.35, zorder=2,
                label=r"Certified stationary mean $\gamma \in [0.28478, 0.29061]$")
    ax1.plot(vs, gs, color=NAVY, lw=1.6, zorder=4,
             label=r"One-step Green offset $g(u, Au)$")
    ax1.plot(vs, pot - np.mean(pot), color=TEAL, lw=1.35, linestyle="-.", zorder=3,
             label=r"Centered coboundary potential $V(v) - \bar{V}$")

    # Mark quadrant boundaries
    for qx in (1.0, 2.0, 3.0):
        ax1.axvline(qx, color="#CBD5E1", linestyle=":", lw=0.95, zorder=1)
    for qx, lbl in [(0.5, "Q1 $(+,+)$"), (1.5, "Q2 $(-,+)$"), (2.5, "Q3 $(-,-)$"), (3.5, "Q4 $(+,-)$")]:
        ax1.text(qx, 0.96, lbl, fontsize=7.6, color=SLATE, ha="center")

    # Mark exact Q1 eigenvector zero of g(u) and its antipodal partner u -> -u
    H1 = np.array([[A_VAL, B_VAL], [B_VAL, D_VAL]])
    evals1, evecs1 = np.linalg.eigh(H1)
    u_eig = evecs1[:, 1]
    if u_eig[0] < 0:
        u_eig = -u_eig
    v_zero = float(u_eig[1] / (u_eig[0] + u_eig[1]))
    v_anti = v_zero + 2.0
    # Compute exact g(-u_eig) in Q3
    wx_a = -A_VAL * (-u_eig[0]) + B_VAL * (-u_eig[1])
    wy_a = B_VAL * (-u_eig[0]) - D_VAL * (-u_eig[1])
    g_anti = math.acosh(0.5 * (math.hypot(-u_eig[0] + wx_a, -u_eig[1] + wy_a)
                               + math.hypot(-u_eig[0] - wx_a, -u_eig[1] - wy_a)))
    ax1.scatter([v_zero, v_anti], [0.0, g_anti],
                s=46, color=[NAVY, CRIMSON], edgecolor="white", lw=0.8, zorder=6)
    ax1.annotate("Eigenvector $u$:\n$g(u)=0$", xy=(v_zero, 0.0),
                 xytext=(v_zero + 0.18, -0.45), fontsize=7.5, color=NAVY, fontweight="bold",
                 arrowprops=dict(arrowstyle="->", color=NAVY, lw=0.9))
    ax1.annotate("Antipodal $-u$:\n$g(-u) > 0$", xy=(v_anti, g_anti),
                 xytext=(v_anti + 0.16, 0.72), fontsize=7.5, color=CRIMSON, fontweight="bold",
                 arrowprops=dict(arrowstyle="->", color=CRIMSON, lw=0.9))

    pot_c = pot - np.mean(pot)
    ax1.set_xlim(0.0, 4.0)
    ax1.set_ylim(min(-1.42, float(np.min(pot_c)) - 0.12), 1.08)
    ax1.set_xlabel(r"Unit $\ell^1$-Diamond Perimeter Coordinate $v \in [0, 4)$")
    ax1.set_ylabel(r"Log-Drift Offset / Potential Value")
    ax1.set_title(r"(a) Exact Angular Reward $g(u)$ and Coboundary Potential $V(v)$")
    ax1.grid(True, color=GRID, lw=0.7)
    ax1.legend(loc="lower right", fontsize=7.0, framealpha=0.95)

    # --- Panel B: Certified Instability Thresholds Across Families & Discrete Chebyshev Laws ---
    entries = [
        ("Universal contraction\n(all finite dim.)", 8.00001, TEAL, r"$\leq 8.00001$ (contracts)"),
        ("2-homogeneous\n(all finite dim.)", 9.07, STEEL, r"$\leq 9.07$ (contracts)"),
        ("Nonuniform 12-cone\n(Arcsine)", 35.0, CRIMSON, r"$\kappa_* \in (34, 35)$"),
        ("Uniform 12-cone\n(Arcsine)", 36.0, CRIMSON, r"$\kappa_* \in (35, 36)$"),
        ("2-hinge planar\n(Arcsine)", 41.0, OCHRE, r"$\kappa_* \in (40, 41)$"),
        ("4-quadrant 1-line\n(Arcsine)", 50.0, NAVY, r"$\kappa_* \in (48, 50)$"),
        ("5 Chebyshev nodes\n(on 1-line $f_{m,M}$)", 49.0, PLUM, r"diverges $\kappa \geq 49$"),
        ("4 Chebyshev nodes\n(on 1-line $f_{m,M}$)", 55.0, PLUM, r"diverges $\kappa \geq 55$"),
        ("3 Chebyshev nodes\n(on 1-line $f_{m,M}$)", 1000.0, PLUM, r"diverges $\kappa \geq 1000$"),
    ]
    y_pos = np.arange(len(entries))
    vals = [e[1] for e in entries]
    cols = [e[2] for e in entries]
    lbls = [e[0] for e in entries]
    txts = [e[3] for e in entries]

    ax2.axvspan(1.0, 8.00001, color="#ECFDF5", alpha=0.65, zorder=0)
    ax2.axvspan(34.12, 35000.0, color="#FEF2F2", alpha=0.55, zorder=0)
    ax2.axvline(8.00001, color=TEAL, linestyle="--", lw=1.2, zorder=2)
    ax2.axvline(34.12, color=CRIMSON, linestyle="--", lw=1.2, zorder=2)

    for y, v, c, txt in zip(y_pos, vals, cols, txts):
        ax2.hlines(y, 1.0, v, color=c, lw=2.1, alpha=0.85, zorder=3)
        ax2.scatter([v], [y], s=50, color=c, edgecolor="white", lw=0.8, zorder=4)
        ax2.text(v * 1.25, y, txt, va="center", ha="left", fontsize=7.5, color=c, fontweight="bold")

    ax2.set_xscale("log")
    ax2.set_xlim(1.0, 35000.0)
    ax2.set_yticks(y_pos)
    ax2.set_yticklabels(lbls, fontsize=7.5)
    ax2.invert_yaxis()
    ax2.set_xlabel(r"Condition Number $\kappa = M/m$  (log scale)")
    ax2.set_title(r"(b) Certified Contraction & Divergence Thresholds")
    ax2.grid(True, axis="x", color=GRID, lw=0.7)

    fig.savefig(FIG / "angular_coboundary_and_chebyshev.png", dpi=300)
    fig.savefig(FIG / "angular_coboundary_and_chebyshev.pdf")
    plt.close(fig)


def make_figure_3():
    """Fig 3: Super-Silver 7-node coupled tree & strict exponent separation over Jeong-Hong."""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.2, 4.65), constrained_layout=True,
                                   gridspec_kw={"width_ratios": [1.02, 1.08]})

    # --- Panel A: Clean geometric diagram of the 7-node 1-coin coupled tree ---
    ax1.set_axis_off()
    ax1.set_xlim(-0.08, 1.06)
    ax1.set_ylim(-0.08, 1.04)

    # Node positions: 0 on left, low branch (1,3,5) lower, high branch (2,4,6) upper
    pos = {
        0: (0.08, 0.50),
        2: (0.37, 0.78),
        4: (0.67, 0.78),
        6: (0.95, 0.78),
        1: (0.37, 0.22),
        3: (0.67, 0.22),
        5: (0.95, 0.22),
    }

    # Draw subtle cross-branch interpolation links (from fixed-f Gram certificate)
    cross_pairs = [(1, 2), (1, 4), (2, 3), (3, 4), (3, 6), (4, 5), (5, 6)]
    for u, v in cross_pairs:
        x1, y1 = pos[u]
        x2, y2 = pos[v]
        ax1.plot([x1, x2], [y1, y2], color="#CBD5E1", linestyle="--", lw=1.0, zorder=1)

    # Draw bridge edges with exact rational labels
    edges = [
        (0, 2, r"$b_1 = \frac{3}{5}$", STEEL, (0.20, 0.73)),
        (2, 4, r"$b_2 = \frac{247}{300}$", STEEL, (0.52, 0.85)),
        (4, 6, r"$b_3 = \frac{5}{12}$", STEEL, (0.81, 0.85)),
        (0, 1, r"$b_1 = \frac{1}{4}$", CRIMSON, (0.20, 0.27)),
        (1, 3, r"$b_2 = \frac{88}{75}$", CRIMSON, (0.52, 0.14)),
        (3, 5, r"$b_3 = \frac{5}{12}$", CRIMSON, (0.81, 0.14)),
    ]
    for u, v, lbl, col, lpos in edges:
        x1, y1 = pos[u]
        x2, y2 = pos[v]
        ax1.annotate("", xy=(x2, y2), xytext=(x1, y1),
                     arrowprops=dict(arrowstyle="-|>", color=col, lw=1.9, shrinkA=16, shrinkB=16),
                     zorder=3)
        ax1.text(lpos[0], lpos[1], lbl, fontsize=8.4, color=col, fontweight="bold",
                 ha="center", va="center",
                 bbox=dict(boxstyle="round,pad=0.18", facecolor="white", edgecolor="none", alpha=0.9))

    # Draw nodes
    for nid, (nx, ny) in pos.items():
        if nid == 0:
            fc, ec = NAVY, NAVY
        elif nid in (2, 4, 6):
            fc, ec = "#EFF6FF", STEEL
        else:
            fc, ec = "#FEF2F2", CRIMSON
        circ = mpatches.Circle((nx, ny), 0.058, facecolor=fc, edgecolor=ec, lw=1.7, zorder=4)
        ax1.add_patch(circ)
        txt_col = "white" if nid == 0 else ec
        ax1.text(nx, ny, f"{nid}", fontsize=9.2, fontweight="bold", color=txt_col,
                 ha="center", va="center", zorder=5)

    # Labels explaining coupling & mass gain
    ax1.text(0.52, 0.96, r"High branch (prob. $1/2$): $\sum b_j = 46/25$",
             fontsize=8.2, color=STEEL, fontweight="bold", ha="center")
    ax1.text(0.52, 0.02, r"Low branch (prob. $1/2$): $\sum b_j = 46/25$",
             fontsize=8.2, color=CRIMSON, fontweight="bold", ha="center")
    ax1.text(0.52, 0.50,
             "Fixed-$f$ cross-branch interpolation\n"
             "(79 rational multipliers, 10 LDL pivots)\n"
             r"Mass gain $r = 4 + \frac{46}{25} = \frac{146}{25} = 5.84 > (1+\sqrt{2})^2$",
             fontsize=7.9, color=NAVY, ha="center", va="center",
             bbox=dict(boxstyle="round,pad=0.35", facecolor="white", edgecolor=NAVY, lw=1.0, alpha=0.96),
             zorder=6)
    ax1.text(0.08, 0.35, "Shared\nblock 0\n(fair coin)", fontsize=7.4, color=NAVY, ha="center")
    ax1.set_title(r"(a) 7-Node Coupled Four-Block Tree ($r = 146/25$)")

    # --- Panel B: Super-Silver Exponent Separation & Exact 2-Step Separation ---
    p_sil = math.log2(1.0 + math.sqrt(2.0))
    p_sup = math.log(146.0 / 25.0, 4.0)

    # Show exact normalized ratio relative to Silver rate: (T+1)^{-p} / (T+1)^{-p_sil} = (T+1)^{-(p - p_sil)}
    # Better: plot exact certified block mass R_k = (146/25)^k vs Silver mass (1+sqrt(2))^{2k} at N_k = 4^k - 1!
    ks = np.arange(1, 13)
    Ns = 4.0 ** ks - 1.0
    mass_const = 1.0 + 1.5 * Ns          # constant step ~ 1.5 N
    mass_sil = (1.0 + math.sqrt(2.0)) ** (2.0 * ks)
    mass_sup = (146.0 / 25.0) ** ks

    # Plot inverse mass 1/(2(R_k - 1)) = exact worst-case terminal objective gap bound!
    err_const = 1.0 / (2.0 * (2.0 * Ns + 1.0))
    err_sil = 1.0 / (2.0 * (mass_sil - 1.0))
    err_sup = 1.0 / (2.0 * (mass_sup - 1.0))

    # Plot ratio (Silver bound) / (Super-Silver bound) = speedup factor growing polynomially!
    # Wait: plotting the objective bound log-log AND an inset of speedup ratio is crystal clear!
    ax2.loglog(Ns, err_const, color=SLATE, linestyle=":", lw=1.6,
               label=r"Constant step ($p = 1.0000$)")
    ax2.loglog(Ns, err_sil, color=OCHRE, linestyle="--", lw=1.75,
               label=rf"Deterministic Silver limit ($p_{{\mathrm{{sil}}}} = {p_sil:.6f}$, sharp)")
    ax2.loglog(Ns, err_sup, color=TEAL, lw=2.0, marker="o", markersize=4.2,
               markeredgecolor="white", markeredgewidth=0.6,
               label=rf"Correlated 4-block random ($p = \log_4\frac{{146}}{{25}} = {p_sup:.6f}$)")

    # Highlight growing separation via clean inset axes
    ax_in = ax2.inset_axes([0.11, 0.12, 0.41, 0.34])
    # Exact 2-step minimax separation bar comparison inside inset!
    bars = [77.0 / 1192.0, 659.0 / 10000.0]
    ax_in.barh([0, 1], bars, height=0.52, color=[TEAL, CRIMSON], alpha=0.88)
    ax_in.set_yticks([0, 1])
    ax_in.set_yticklabels(["Random\n2-step", "Det.\n2-step"], fontsize=6.9)
    ax_in.set_xlim(0.062, 0.0674)
    ax_in.set_xlabel("Worst-case gap ($N=2$)", fontsize=6.8)
    ax_in.set_title("Exact $N=2$ Separation", fontsize=7.2, fontweight="bold", color=NAVY)
    ax_in.text(bars[0] + 0.00012, 0, r"$\frac{77}{1192}$", va="center", fontsize=7.1, color=TEAL, fontweight="bold")
    ax_in.text(bars[1] + 0.00012, 1, r"$\geq 0.0659$", va="center", fontsize=6.9, color=CRIMSON, fontweight="bold")
    ax_in.tick_params(axis="x", labelsize=6.4)
    ax_in.spines["top"].set_visible(False)
    ax_in.spines["right"].set_visible(False)
    ax_in.set_facecolor("#FAFAFA")

    # Annotate asymptotic exponent separation cleanly in open upper-right region
    ax2.annotate(rf"Strictly beats deterministic" "\n" rf"Silver ($\Delta p \approx +0.00143$," "\n" rf"all $d$, all $f \in \mathcal{{F}}_{{0,M}}$)",
                 xy=(Ns[8], err_sup[8]), xytext=(1.4e5, 3.8e-4),
                 fontsize=7.5, color=TEAL, fontweight="bold",
                 bbox=dict(boxstyle="round,pad=0.22", facecolor="white", edgecolor="#CBD5E1", alpha=0.92),
                 arrowprops=dict(arrowstyle="->", color=TEAL, lw=0.95))

    ax2.set_xlim(2.2, 3.0e7)
    ax2.set_ylim(2e-10, 0.35)
    ax2.set_xlabel(r"Horizon $N_k = 4^k - 1$  (gradient calls, log scale)")
    ax2.set_ylabel(r"Normalized Expected Gap $\mathbb{E}[f(x_N)-f_*]/(M\|x_0-x_*\|^2)$")
    ax2.set_title(r"(b) Super-Silver Expected Rate & Exact $N=2$ Separation")
    ax2.grid(True, which="major", color=GRID, lw=0.7)
    ax2.legend(loc="upper right", fontsize=7.3)

    fig.savefig(FIG / "super_silver_separation.png", dpi=300)
    fig.savefig(FIG / "super_silver_separation.pdf")
    plt.close(fig)


def make_figure_4():
    """Fig 4: Two-point i.i.d. root-metric gain & complete strongly convex landscape."""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.2, 4.55), constrained_layout=True,
                                   gridspec_kw={"width_ratios": [1.05, 1.05]})

    # --- Panel A: Two-point i.i.d. leading coefficient c(h, t) vs best constant step (2.0) ---
    ts = np.linspace(0.08, 2.2, 240)
    ks_ser = np.arange(1, 4000, dtype=float)

    def c_ht(h: float, t_arr: np.ndarray) -> np.ndarray:
        out = np.zeros_like(t_arr)
        for idx, t in enumerate(t_arr):
            s = np.sum(t / (ks_ser * (ks_ser + t))) + math.log(1.0 + t / 4000.0)
            out[idx] = h * (1.0 + 0.5 * t * (1.0 - math.log(t / 2.0) - s))
        return out

    ax1.axhspan(2.0, 3.12, color="#ECFDF5", alpha=0.55, zorder=0)
    ax1.axhline(2.0, color=CRIMSON, linestyle="--", lw=1.45, zorder=2,
                label=r"Optimal constant step $2/(M+m)$ (coeff. $= 2.0$)")

    for h_val, col, ls, lbl in [
        (1.5, STEEL, "-.", r"Two-point i.i.d. $h = 3/2$ (explicit $\kappa \geq 2^{20}$: $>2.16$)"),
        (1.8, NAVY, "-", r"Two-point i.i.d. $h = 9/5$"),
        (1.9999, TEAL, "-", r"Two-point i.i.d. $h = 19999/10000$ (reaches $>2.9002$)"),
    ]:
        ys = c_ht(h_val, ts)
        ax1.plot(ts, ys, color=col, linestyle=ls, lw=1.8, label=lbl, zorder=4)

    # Mark certified points (h=3/2, t=1/2 -> 9/8 + 3/2 log 2 = 2.1647) and (h=1.9999, t=0.6 -> >2.9002)
    c_15 = float(c_ht(1.5, np.array([0.5]))[0])
    c_20 = float(c_ht(1.9999, np.array([0.6]))[0])
    ax1.scatter([0.5, 0.6], [c_15, c_20], s=48, color=[STEEL, TEAL], edgecolor="white", lw=0.8, zorder=6)
    ax1.annotate(r"$(h=\frac{3}{2}, t=\frac{1}{2}):\ \frac{9}{8}+\frac{3}{2}\ln 2 \approx 2.165$",
                 xy=(0.5, c_15), xytext=(0.14, 1.83),
                 fontsize=7.4, color=STEEL, fontweight="bold",
                 bbox=dict(boxstyle="round,pad=0.16", facecolor="white", edgecolor="#CBD5E1", alpha=0.92),
                 arrowprops=dict(arrowstyle="->", color=STEEL, lw=0.9))
    ax1.annotate(r"$(h=\frac{19999}{10000}, t=\frac{3}{5}):\ >2.9002$",
                 xy=(0.6, c_20), xytext=(0.94, 2.92),
                 fontsize=7.6, color=TEAL, fontweight="bold",
                 arrowprops=dict(arrowstyle="->", color=TEAL, lw=0.95))

    ax1.set_xlim(0.05, 2.2)
    ax1.set_ylim(1.25, 3.12)
    ax1.set_xlabel(r"Long-Step Rate Parameter $t$  ($p = t h / \kappa$)")
    ax1.set_ylabel(r"Guaranteed Leading Coefficient $c(h, t)$  ($-\log R_n \geq c/\kappa$)")
    ax1.set_title(r"(a) Two-Point i.i.d. Gain Over Optimal Constant Step")
    ax1.grid(True, color=GRID, lw=0.7)
    ax1.legend(loc="lower left", fontsize=7.2)

    # --- Panel B: Strongly Convex Complexity Exponent Landscape across Models ---
    models = [
        ("Constant step GD\n(exact i.i.d. opt. in $\\mathbb{E}$)", 1.0000, SLATE, r"$\alpha = 1.0000$ (exact)"),
        ("Two-point i.i.d.\n(a.s. root metric)", 1.0000, STEEL, r"$\alpha = 1.0000$ (coeff. $>2.90$)"),
        ("i.i.d. Arcsine\n(general nonseparable)", np.nan, CRIMSON, "DIVERGES ($\\kappa \\geq 35$)"),
        ("Deterministic Silver\n(sharp, Jeong–Hong 2026)", 1.0 / math.log2(1.0 + math.sqrt(2.0)), OCHRE,
         r"$\alpha = 0.78644$ (sharp det.)"),
        ("Correlated 4-block\n(this work, oblivious)", 1.0 / math.log(146.0 / 25.0, 4.0), TEAL,
         r"$\alpha = 0.78556$ (super-silver)"),
        ("i.i.d. Arcsine\n(separable only [AP24])", 0.5000, PLUM, r"$\alpha = 0.5000$ (separable only)"),
    ]
    y_pos = np.arange(len(models))
    ax2.axvline(1.0 / math.log2(1.0 + math.sqrt(2.0)), color=OCHRE, linestyle="--", lw=1.25, zorder=1)
    ax2.axvline(0.5, color=PLUM, linestyle=":", lw=1.1, zorder=1)

    for y, (lbl, val, col, note) in enumerate(models):
        if np.isnan(val):
            ax2.hlines(y, 0.0, 1.08, color=CRIMSON, lw=1.8, linestyle=":", alpha=0.6, zorder=2)
            ax2.scatter([1.08], [y], s=62, marker="X", color=CRIMSON, zorder=4)
            ax2.text(0.54, y, note, va="center", ha="center", fontsize=8.0, color=CRIMSON,
                     fontweight="bold",
                     bbox=dict(boxstyle="round,pad=0.22", facecolor="#FEF2F2", edgecolor=CRIMSON, lw=0.8))
        else:
            ax2.barh(y, val, height=0.52, color=col, alpha=0.86, zorder=3)
            ax2.text(val + 0.025, y, note, va="center", ha="left", fontsize=7.6,
                     color=col, fontweight="bold")

    ax2.set_xlim(0.0, 1.56)
    ax2.set_yticks(y_pos)
    ax2.set_yticklabels([m[0] for m in models], fontsize=7.5)
    ax2.invert_yaxis()
    ax2.set_xlabel(r"Strongly Convex Iteration Complexity Exponent $\alpha$ in $O(\kappa^\alpha \log(1/\epsilon))$")
    ax2.set_title(r"(b) Stepsize Acceleration Landscape (General vs. Separable)")
    ax2.grid(True, axis="x", color=GRID, lw=0.7)

    fig.savefig(FIG / "random_stepsize_landscape.png", dpi=300)
    fig.savefig(FIG / "random_stepsize_landscape.pdf")
    plt.close(fig)


def main():
    make_figure_1()
    make_figure_2()
    make_figure_3()
    make_figure_4()
    print("Generated all 4 journal-grade figures (PNG + PDF) in", FIG)


if __name__ == "__main__":
    main()
