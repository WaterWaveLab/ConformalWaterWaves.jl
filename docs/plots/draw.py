# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
from pathlib import Path
import csv
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection

import manuscript_style as hs
from style import curve, docs, save

DATA = docs / "data"


def read_csv(name):
    with open(DATA / name, newline="") as f:
        rows = list(csv.DictReader(f))
    return rows


def check_and_save(fig, key, description):
    issues = hs.check_overlaps(fig)
    if issues:
        raise RuntimeError(f"OVERLAP in {key}: {issues}")
    save(fig, key, description)


def top_legend(ax, ncol=2, fontsize=7.0, y=1.01):
    ax.legend(
        loc="lower left",
        bbox_to_anchor=(0.0, y),
        ncol=ncol,
        fontsize=fontsize,
        borderaxespad=0.0,
        handlelength=1.8,
        columnspacing=0.9,
        handletextpad=0.45,
    )


def draw_cover_overturn():
    surf = read_csv("cover_overturn.csv")
    grid = read_csv("cover_grid.csv")
    xs = np.array([float(r["x"]) for r in surf])
    ys = np.array([float(r["y"]) for r in surf])
    # Draw two adjacent wavelengths centered on overhanging bulb
    xs_full = np.concatenate([xs - 2 * np.pi, xs, xs + 2 * np.pi])
    ys_full = np.concatenate([ys, ys, ys])

    # Reshape interior conformal grid (41 beta levels x 121 alpha levels)
    n_beta = 41
    n_alpha = 121
    gx = np.array([float(r["x"]) for r in grid]).reshape(n_beta, n_alpha)
    gy = np.array([float(r["y"]) for r in grid]).reshape(n_beta, n_alpha)
    gs = np.array([float(r["speed"]) for r in grid]).reshape(n_beta, n_alpha)

    fig, ax = plt.subplots(figsize=(hs.WIDTH, 2.75), constrained_layout=True)
    # Filled subsurface speed field using cavity colormap across [-π, π] shifted copy
    for shift in (-2 * np.pi, 0.0):
        pcm = ax.pcolormesh(
            gx + shift, gy, gs, shading="gouraud",
            cmap=hs.DENSITY_COLORMAP, vmin=0.0, vmax=float(np.max(gs)),
            rasterized=True,
        )
    # Light interior conformal grid lines (every 4th β and every 8th α)
    for shift in (-2 * np.pi, 0.0):
        for ib in range(0, n_beta, 4):
            ax.plot(gx[ib] + shift, gy[ib], color=hs.INK, lw=0.45, alpha=0.35)
        for ia in range(0, n_alpha, 8):
            ax.plot(gx[:, ia] + shift, gy[:, ia], color=hs.INK, lw=0.45, alpha=0.35)

    # Free surface curve in bold navy (full overhanging capillary trough centered at x = 0)
    ax.plot(xs_full, ys_full, color=hs.NAVY, lw=2.0, label="Free surface (A = 0.43)")
    ax.set_xlim(-np.pi, np.pi)
    ax.set_ylim(-3.85, 1.15)
    ax.set_xlabel("Horizontal position x (m)")
    ax.set_ylabel("Vertical position y (m)")
    cbar = fig.colorbar(pcm, ax=ax, pad=0.02, shrink=0.92)
    cbar.set_label("Fluid speed |u| (m/s)")
    check_and_save(fig, "cover_overturn",
         "Overturning Crapper capillary wave at A = 0.43 with conformal coordinate lines and speed field.")


def draw_stokes_solitary():
    st = read_csv("stokes_profile.csv")
    cons = read_csv("stokes_conservation.csv")
    sol = read_csv("solitary_profile.csv")

    fig, axes = plt.subplots(1, 2, figsize=(hs.WIDTH, 3.05), constrained_layout=True)
    fig.get_layout_engine().set(w_pad=0.08, wspace=0.08)

    # Panel (a): Stokes periodic profile + Solitary wave crest comparison
    ax = axes[0]
    x_st = np.array([float(r["x"]) for r in st])
    y_st = np.array([float(r["y"]) for r in st])
    x_sol = np.array([float(r["x"]) for r in sol])
    y_sol = np.array([float(r["y"]) for r in sol])
    curve(ax, 0, x_st - np.pi, y_st, r"Stokes ($k H_w / 2 = 0.25$)", every=16)
    curve(ax, 1, x_sol / 3.0, y_sol, "Solitary (F = 1.274, x/3)", every=24)
    ax.set_xlim(-np.pi, np.pi)
    ax.set_xlabel("Scaled position (m)")
    ax.set_ylabel("Elevation y (m)")
    ax.set_title("(a) Exact steady waves", loc="left", pad=34)
    top_legend(ax, ncol=1, fontsize=6.8)

    # Panel (b): 20-period Hamiltonian and momentum relative drift
    ax = axes[1]
    per = np.array([float(r["period"]) for r in cons])[1:]
    e_err = np.maximum(np.array([float(r["energy_rel_err"]) for r in cons])[1:], 1e-16)
    m_err = np.maximum(np.array([float(r["momentum_rel_err"]) for r in cons])[1:], 1e-16)
    curve(ax, 0, per, e_err, "Energy drift", every=4)
    curve(ax, 1, per, m_err, "Momentum drift", every=4)
    ax.set_yscale("log")
    ax.set_xlabel("Wave periods t / T")
    ax.set_ylabel("Relative error")
    ax.set_title("(b) 20-period conservation", loc="left", pad=34)
    top_legend(ax, ncol=2, fontsize=6.8)

    check_and_save(fig, "stokes_solitary",
         "Exact Stokes and Babenko solitary wave profiles paired with 20-period conservation errors.")


def draw_crapper_overhang():
    fam = read_csv("crapper_family.csv")
    stat = read_csv("crapper_stationarity.csv")

    fig, axes = plt.subplots(1, 2, figsize=(hs.WIDTH, 3.30), constrained_layout=True)

    ax = axes[0]
    As_unique = sorted(set(float(r["A"]) for r in fam))
    labels = ["A = 0.20", "A = 0.35", "A = √2−1", "A = 0.43", "A* − 10⁻⁶"]
    for idx, (A, lbl) in enumerate(zip(As_unique, labels)):
        pts = [(float(r["x"]), float(r["y"])) for r in fam if abs(float(r["A"]) - A) < 1e-7]
        xs = np.array([p[0] for p in pts])
        ys = np.array([p[1] for p in pts])
        # Repeat across [-π, π] so the overhanging trough and self-contact bubble sit at x = 0
        xs_c = np.concatenate([xs - 2 * np.pi, xs])
        ys_c = np.concatenate([ys, ys])
        mask = (xs_c >= -np.pi - 0.15) & (xs_c <= np.pi + 0.15)
        curve(ax, idx, xs_c[mask], ys_c[mask], lbl, every=32)
    ax.set_xlim(-np.pi, np.pi)
    ax.set_xlabel("Horizontal position x (m)")
    ax.set_ylabel("Elevation y (m)")
    ax.set_title("(a) Crapper family to self-contact", loc="left", pad=44)
    top_legend(ax, ncol=2, fontsize=6.5)

    ax = axes[1]
    th = np.array([float(r["theta"]) for r in stat])
    Fth = np.array([float(r["F_theta"]) for r in stat])
    curve(ax, 0, th, Fth, "F(θ) = 2 sin(θ)/θ − cos(θ)", every=25)
    th_star = 2.08157597781810
    F_star = 2 * np.sin(th_star) / th_star - np.cos(th_star)
    ax.plot([th_star], [F_star], marker="o", ms=5.5, mfc="white", mec=hs.WINE, mew=1.4,
            ls="none", label="Maximum θ* ≈ 2.082")
    ax.axvline(th_star, color=hs.SLATE, ls=":", lw=0.8)
    ax.set_xlabel("Contact angle θ (rad)")
    ax.set_ylabel("F(θ)")
    ax.set_title("(b) Contact maximum proof", loc="left", pad=44)
    top_legend(ax, ncol=1, fontsize=6.5)

    check_and_save(fig, "crapper_overhang",
         "Crapper capillary wave family up to self-contact and stationarity maximum curve F(θ).")


def draw_bathymetry():
    sh = read_csv("bathymetry_shoaling.csv")
    mv = read_csv("bathymetry_moving_power.csv")

    fig, axes = plt.subplots(1, 2, figsize=(hs.WIDTH, 3.05), constrained_layout=True)
    fig.get_layout_engine().set(w_pad=0.08, wspace=0.08)

    ax = axes[0]
    ts_unique = sorted(set(float(r["t"]) for r in sh))
    for idx, t_val in enumerate(ts_unique):
        sub = [r for r in sh if abs(float(r["t"]) - t_val) < 1e-6]
        xs = np.array([float(r["x"]) for r in sub])
        ym = np.array([float(r["eta_mean"]) for r in sub])
        curve(ax, idx, xs, ym, f"t = {t_val:.1f} s", every=16)
    sub0 = [r for r in sh if abs(float(r["t"]) - ts_unique[0]) < 1e-6]
    xs0 = np.array([float(r["x"]) for r in sub0])
    bed0 = np.array([float(r["bed_y"]) for r in sub0])
    ax.fill_between(xs0, -1.15, bed0, color=hs.SAND, edgecolor=hs.INK, lw=0.9)
    ax.set_xlim(0.0, 2 * np.pi)
    ax.set_ylim(-1.12, 0.22)
    ax.set_xlabel("Horizontal position x (m)")
    ax.set_ylabel("Elevation y (m)")
    ax.set_title("(a) Shoaling over mound", loc="left", pad=34)
    top_legend(ax, ncol=3, fontsize=6.5)

    ax = axes[1]
    t_mv = np.array([float(r["t"]) for r in mv])
    dE = np.array([float(r["delta_energy"]) for r in mv])
    wk = np.array([float(r["cum_work"]) for r in mv])
    curve(ax, 0, t_mv, dE, "Energy change ΔH", every=25)
    curve(ax, 1, t_mv, wk, r"Bed work $\int (p_{\mathrm{b}} - \rho g b)(-b_t)\,dX\,dt$", every=25)
    ax.set_xlabel("Time t (s)")
    ax.set_ylabel("Energy / work (J/m)")
    ax.set_title("(b) Moving-bed power balance", loc="left", pad=34)
    top_legend(ax, ncol=1, fontsize=6.5)

    check_and_save(fig, "bathymetry",
         "Nonlinear shoaling over a submerged mound and moving-bed mechanical power balance.")


def draw_dyachenko_faraday():
    dy = read_csv("dyachenko_compare.csv")
    ft = read_csv("faraday_tongues.csv")

    fig, axes = plt.subplots(1, 2, figsize=(hs.WIDTH, 3.25), constrained_layout=True)

    ax = axes[0]
    t = np.array([float(r["t"]) for r in dy])[1:]
    rd = np.maximum(np.array([float(r["rel_diff"]) for r in dy])[1:], 1e-16)
    es = np.maximum(np.array([float(r["energy_sf_err"]) for r in dy])[1:], 1e-16)
    er = np.maximum(np.array([float(r["energy_rv_err"]) for r in dy])[1:], 1e-16)
    curve(ax, 0, t, rd, "(y, φ) vs (R, V) y-diff", every=4)
    curve(ax, 1, t, es, "Surface energy drift", every=4)
    curve(ax, 2, t, er, "Dyachenko energy drift", every=4)
    ax.set_yscale("log")
    ax.set_xlabel("Time t (s)")
    ax.set_ylabel("Relative error")
    ax.set_title("(a) Deep Euler vs Dyachenko", loc="left", pad=44)
    top_legend(ax, ncol=1, fontsize=6.4)

    ax = axes[1]
    ps = sorted(set(float(r["p_mathieu"]) for r in ft))
    qs = sorted(set(float(r["q_mathieu"]) for r in ft))
    P = np.array(ps)
    Q = np.array(qs)
    Z = np.array([float(r["growth_rate"]) for r in ft]).reshape(len(P), len(Q)).T
    pcm = ax.pcolormesh(P, Q, Z, shading="gouraud", cmap=hs.DENSITY_COLORMAP, rasterized=True)
    ax.contour(P, Q, Z, levels=[1e-3], colors=[hs.WINE], linewidths=1.0)
    ax.set_xlabel(r"Mathieu parameter $p_1 = 4\omega_1^2 / \omega_F^2$")
    ax.set_ylabel(r"Forcing $q_1$")
    ax.set_title("(b) Faraday stability tongues", loc="left", pad=44)
    cbar = fig.colorbar(pcm, ax=ax, pad=0.02, shrink=0.92)
    cbar.set_label("Growth σ (s⁻¹)")

    check_and_save(fig, "dyachenko_faraday",
         "Agreement between deep ConformalEuler and Dyachenko variables alongside Faraday Mathieu stability tongues.")


def draw_ehd_welding():
    disp = read_csv("ehd_dispersion.csv")
    cons = read_csv("ehd_conservation.csv")

    fig, axes = plt.subplots(1, 2, figsize=(hs.WIDTH, 3.10), constrained_layout=True)

    ax = axes[0]
    chis = sorted(set(float(r["chi"]) for r in disp))
    for idx, ch in enumerate(chis):
        sub = [r for r in disp if abs(float(r["chi"]) - ch) < 1e-6]
        ks = np.array([float(r["k"]) for r in sub])
        wr = np.array([float(r["omega_re"]) for r in sub])
        curve(ax, idx, ks, wr, f"χ = {ch:.2f}", every=20)
    ax.set_xlabel("Wavenumber k (rad/m)")
    ax.set_ylabel("Real frequency Re(ω) (rad/s)")
    ax.set_title("(a) EHD dispersion softening", loc="left", pad=34)
    top_legend(ax, ncol=3, fontsize=6.3)

    ax = axes[1]
    t = np.array([float(r["t"]) for r in cons])[1:]
    ee = np.maximum(np.array([float(r["energy_rel_err"]) for r in cons])[1:], 1e-16)
    wr = np.maximum(np.array([float(r["weld_residual"]) for r in cons])[1:], 1e-16)
    curve(ax, 0, t, ee, "EHD energy drift", every=4)
    curve(ax, 1, t, wr, "Welding residual", every=4)
    ax.set_yscale("log")
    ax.set_xlabel("Time t (s)")
    ax.set_ylabel("Error / residual")
    ax.set_title("(b) Nonlinear EHD conservation", loc="left", pad=34)
    top_legend(ax, ncol=1, fontsize=6.5)

    check_and_save(fig, "ehd_welding",
         "Electrohydrodynamic dispersion softening toward the critical electric field and nonlinear welding conservation.")


def draw_subsurface():
    fld = read_csv("subsurface_field.csv")
    surf = read_csv("subsurface_surface.csv")
    bp = read_csv("bed_pressure.csv")

    fig, axes = plt.subplots(1, 2, figsize=(hs.WIDTH, 3.05), constrained_layout=True)
    fig.get_layout_engine().set(w_pad=0.08, wspace=0.08)

    ax = axes[0]
    nx, ny = 64, 25
    X = np.array([float(r["X"]) for r in fld]).reshape(nx, ny)
    Y = np.array([float(r["Y"]) for r in fld]).reshape(nx, ny)
    P = np.array([float(r["p_dyn"]) for r in fld]).reshape(nx, ny)
    U = np.array([float(r["u"]) for r in fld]).reshape(nx, ny)
    V = np.array([float(r["v"]) for r in fld]).reshape(nx, ny)
    xs_top = np.array([float(r["x"]) for r in surf])
    ys_top = np.array([float(r["y"]) for r in surf])
    pmax = float(np.max(np.abs(P)))
    pcm = ax.pcolormesh(X, Y, P, shading="gouraud", cmap=hs.SIGNED_COLORMAP,
                        vmin=-pmax, vmax=pmax, rasterized=True)
    qv = ax.quiver(X[::6, ::5], Y[::6, ::5], U[::6, ::5], V[::6, ::5],
                   color=hs.INK, scale=9.0, width=0.0045)
    ax.quiverkey(qv, 0.78, 1.045, 0.5, "0.5 m/s", labelpos="E",
                 coordinates="axes", fontproperties={"size": 6.8})
    ax.plot(xs_top, ys_top, color=hs.NAVY, lw=1.6)
    ax.set_xlim(0.0, 2 * np.pi)
    ax.set_ylim(-1.2, float(np.max(ys_top)) + 0.14)
    ax.set_xlabel("Horizontal position X (m)")
    ax.set_ylabel("Vertical position Y (m)")
    ax.set_title(r"(a) Subsurface velocity and $p_{\mathrm{dyn}}$", loc="left", pad=34)
    cbar = fig.colorbar(pcm, ax=ax, pad=0.015, shrink=0.92)
    cbar.set_label(r"$p_{\mathrm{dyn}}$ (Pa)", labelpad=2)

    ax = axes[1]
    xb = np.array([float(r["x"]) for r in bp])
    pe = np.array([float(r["p_bed_exact"]) for r in bp]) - np.array([float(r["p_hydrostatic"]) for r in bp])
    pa = np.array([float(r["p_bed_airy"]) for r in bp]) - np.array([float(r["p_hydrostatic"]) for r in bp])
    curve(ax, 0, xb, pe, r"Exact conformal bed $p_{\mathrm{dyn}}$", every=16)
    curve(ax, 1, xb, pa, "Linear Airy 1/cosh(kd)", every=16)
    ax.set_xlim(0.0, 2 * np.pi)
    ax.set_xlabel("Seabed position x (m)")
    ax.set_ylabel("Dynamic bed pressure (Pa)")
    ax.set_title("(b) Nonlinear vs linear bed pressure", loc="left", pad=34)
    top_legend(ax, ncol=1, fontsize=6.5)

    check_and_save(fig, "subsurface",
         "Subsurface velocity vectors, dynamic pressure field, and seabed pressure comparison beneath a steep wave.")


def draw_precision_operators():
    pl = read_csv("precision_ladder.csv")
    to = read_csv("temporal_order.csv")

    fig, axes = plt.subplots(1, 2, figsize=(hs.WIDTH, 3.25), constrained_layout=True)

    ax = axes[0]
    bits = [int(r["bits"]) for r in pl]
    errs = np.maximum(np.array([float(r["rel_error"]) for r in pl]), 1e-70)
    lbls = [f"{r['precision']}\n({b} b)" for r, b in zip(pl, bits)]
    xpos = np.arange(len(pl))
    ax.semilogy(xpos, errs, **hs.series(0), markersize=5, linewidth=1.4)
    ax.set_xticks(xpos)
    ax.set_xticklabels(lbls, fontsize=6.8)
    ax.set_xlim(-0.35, len(pl) - 0.65)
    ax.set_xlabel("Floating-point precision")
    ax.set_ylabel("Relative elevation error")
    ax.set_title("(a) Four-precision convergence", loc="left", pad=44)

    ax = axes[1]
    methods = [("ETDRK43", "ETDRK43 (order 4)"),
               ("LawsonDP54", "LawsonDP54 (order 5)"),
               ("LawsonVerner8", "LawsonVerner(8) (order 8)")]
    for idx, (mkey, mlbl) in enumerate(methods):
        sub = [r for r in to if r["method"] == mkey]
        hs_vals = np.array([float(r["step"]) for r in sub])
        es_vals = np.maximum(np.array([float(r["error"]) for r in sub]), 1e-16)
        curve(ax, idx, hs_vals, es_vals, mlbl, every=1)
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xticks([0.025, 0.05, 0.1, 0.2, 0.3])
    ax.set_xticklabels(["0.025", "0.05", "0.1", "0.2", "0.3"])
    ax.xaxis.set_minor_formatter(plt.NullFormatter())
    ax.set_xlabel("Time step Δt (s)")
    ax.set_ylabel("State error norm")
    ax.set_title("(b) Temporal convergence orders", loc="left", pad=44)
    top_legend(ax, ncol=1, fontsize=6.4)

    check_and_save(fig, "precision_operators",
         "Four-precision convergence ladder from Float32 to BigFloat and temporal integrator order curves.")


if __name__ == "__main__":
    draw_cover_overturn()
    draw_stokes_solitary()
    draw_crapper_overhang()
    draw_bathymetry()
    draw_dyachenko_faraday()
    draw_ehd_welding()
    draw_subsurface()
    draw_precision_operators()
    print("All 8 house-style SVGs generated successfully.")
