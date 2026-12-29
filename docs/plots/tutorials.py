# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
"""Physical fields and precision tests sampled by the four Julia tutorials."""
from pathlib import Path
import sys

from anim_helper import fig_to_rgb, save_gif
from style import docs, hs, np, plt, save


def read(key):
    return np.loadtxt(Path(sys.argv[1]) / (key + ".csv"), delimiter=",", skiprows=2)


def groups(key):
    a = read(key)
    return np.split(a, np.flatnonzero(np.diff(a[:, 0])) + 1)


def check(fig, name):
    if problems := hs.check_overlaps(fig):
        raise ValueError((name, problems))


def drawing(fig, name, description):
    check(fig, name)
    save(fig, name, description)


def sequence(key, description, data, selected, draw, stamp, xlabel, ylabel,
             *, periodic=False, height=2.37):
    """Use one set of samples, one drawing function and the same limits in both media."""
    if not 36 <= len(data) <= 56 or len(selected) != 3:
        raise ValueError(f"Check the frame selection for {key}")
    fig, axes = plt.subplots(1, 3, sharey=True, figsize=(hs.WIDTH, height))
    for ax, i in zip(axes, selected):
        draw(ax, data[i])
        ax.set_title(stamp(data[i]), loc="center", fontsize=10, pad=5)
    axes[0].set_ylabel(ylabel)
    axes[1].set_xlabel(xlabel)
    handles, labels = axes[0].get_legend_handles_labels()
    if handles:
        fig.legend(handles, labels, loc="outside upper center", ncol=len(handles))
    limits = axes[0].get_xlim(), axes[0].get_ylim()
    drawing(fig, key, description)

    fig, ax = plt.subplots(figsize=(hs.WIDTH, 3.15), dpi=150, layout="none")
    fig.patch.set_facecolor(hs.PAPER)
    fig.subplots_adjust(left=.148, bottom=.205, top=.815, right=.96)
    frames = []
    for i, frame in enumerate(data):
        ax.clear()
        ax.set_facecolor(hs.PAPER)
        draw(ax, frame)
        ax.set(xlabel=xlabel, ylabel=ylabel)
        if (ax.get_xlim(), ax.get_ylim()) != limits:
            raise ValueError(f"Changing scale in {key} frame {i}")
        if handles:
            ax.legend(loc="center left", bbox_to_anchor=(.08, .91), bbox_transform=fig.transFigure,
                      ncol=len(handles), borderaxespad=0, fontsize=9.5)
        badge = ax.text(.942, .91, stamp(frame), transform=fig.transFigure,
                        va="center", ha="right", color=hs.INK, fontsize=10,
                        bbox=dict(boxstyle="round,pad=.29", fc=hs.PAPER, ec=hs.MIST, lw=.8))
        check(fig, (key, i))
        renderer = fig.canvas.get_renderer()
        for box in (ax.get_tightbbox(renderer), badge.get_bbox_patch().get_window_extent(renderer)):
            if not fig.bbox.contains(*box.min) or not fig.bbox.contains(*box.max):
                raise ValueError(f"{key} frame {i} extends beyond its canvas")
        frames.append(fig_to_rgb(fig))
    plt.close(fig)
    path = save_gif(frames, docs / "figures" / (key + ".gif"), fps=16,
                    end_hold_ms=0 if periodic else 500, max_colors=64, dither=False)
    print(f"{key}: {len(frames)} frames, {path.stat().st_size:,} bytes")
    if path.stat().st_size >= 650_000:
        raise ValueError(f"{path} exceeds the size limit")


def seconds(frame):
    return f"t = {frame[0, 0]:.2f} s"


def steep():
    x, z, wave = read("gravity").T
    steepness, linear, third, steady = read("speeds").T
    fig, (a, b) = plt.subplots(1, 2, figsize=(hs.WIDTH, 2.76))
    a.axhline(0, color=hs.MIST, lw=.75)
    a.fill_between(x, z, wave, color=hs.TEAL, alpha=.16)
    a.plot(x, z, color=hs.NAVY, label="Steady wave")
    a.plot(x, wave, color=hs.WINE, ls=hs.DASHES[1], label="Sinusoid")
    a.set(xlabel="Position (m)", ylabel="Elevation (m)", xticks=[-3, 0, 3], xlim=(-np.pi, np.pi))
    for i, values, label in [(1, linear, "Linear"), (2, third, "Third order")]:
        b.semilogy(steepness, steady-values, **hs.series(i), ms=3.7, label=label)
    b.set(xlabel="Steepness", ylabel="Speed deficit (m/s)", xticks=[.05, .15, .25],
          yticks=[1e-7, 1e-5, 1e-3, 1e-1])
    hs.legend_outside(fig, ncol=4)
    drawing(fig, "steep_speed", "The crest sharpens at steepness 0.25. The speed errors of linear and third-order theory increase with steepness.")

    alpha, x, z, stretch = read("fold").T
    fig, (a, b) = plt.subplots(1, 2, figsize=(hs.WIDTH, 2.79))
    a.plot(x, z, color=hs.NAVY, label="Parametric surface")
    a.plot(np.where(stretch < 0, x, np.nan), z, color=hs.WINE, ls=hs.DASHES[2], lw=2.3,
           label="Negative stretch")
    a.set(xlabel="Position (m)", ylabel="Elevation (m)", xlim=(-.18, .18),
          ylim=(-3.55, -1.79), xticks=[-.15, 0, .15])
    b.axhline(0, color=hs.SLATE, lw=.8)
    b.fill_between(alpha, stretch, 0, where=stretch < 0, interpolate=True, color=hs.WINE, alpha=.16)
    b.plot(alpha, stretch, color=hs.NAVY)
    b.plot(alpha, np.where(stretch < 0, stretch, np.nan), color=hs.WINE, ls=hs.DASHES[2], lw=2.3)
    b.set(xlabel="Conformal label (m)", ylabel="Horizontal stretch", xlim=(-2.1, 2.1),
          ylim=(-.08, .19), xticks=[-2, -1, 0, 1, 2])
    hs.legend_outside(fig)
    drawing(fig, "trough_fold", "Two intervals of negative horizontal stretch correspond to the inward folds of the capillary trough.")

    def trough(ax, rows):
        # Extend the ordered curve on each side of the seam. Sorting by x
        # would remove the folds. Close the fluid polygon below the window.
        _, x, z, stretch = rows.T
        X = np.concatenate((x-2*np.pi, x, x+2*np.pi))
        Z = np.tile(z, 3)
        mask = np.tile(stretch, 3) < 0
        ax.fill(np.r_[X, X[-1], X[0]], np.r_[Z, -4, -4], color=hs.TEAL, alpha=.19, lw=0)
        ax.plot(X, Z, color=hs.NAVY, lw=1.65, label="Surface")
        ax.plot(np.where(mask, X, np.nan), Z, color=hs.WINE, ls=hs.DASHES[2], lw=2.2,
                label="Negative stretch")
        ax.set(xlim=(-.9, 7.18), ylim=(-3.74, 1.12), xticks=[0, 3, 6], yticks=[-3, -2, -1, 0, 1],
               aspect="equal")

    sequence("capillary_passage", "A smooth overhanging trough travels right and returns after one wavelength. The dashed segments have negative horizontal stretch.",
             groups("capillary"), (0, 16, 32), trough, seconds, "Position (m)", "Elevation (m)",
             periodic=True, height=2.05)


def bathymetry():
    strip = read("strip")
    cols = len(np.unique(strip[:, 0]))
    x, z = (values.reshape(-1, cols) for values in strip[:, 2:].T)
    fig, ax = plt.subplots(figsize=(hs.WIDTH, 2.58))
    ax.fill_between(x[0], -1.08, z[0], color=hs.SAND)
    ax.fill(np.r_[x[0], x[-1, ::-1]], np.r_[z[0], z[-1, ::-1]], color=hs.TEAL, alpha=.08)
    ax.plot(x[5:-1:5].T, z[5:-1:5].T, color=hs.TEAL, lw=.65, alpha=.68)
    ax.plot(x[:, ::10], z[:, ::10], color=hs.SLATE, lw=.65, alpha=.75)
    ax.plot(x[-1], z[-1], **hs.series(0), ms=3.6, markevery=10, label="Free surface")
    ax.plot(x[0], z[0], **hs.series(3), ms=3.6, markevery=10, label="Bed")
    ax.set(xlabel="Position (m)", ylabel="Height (m)", xlim=(-.06, 2*np.pi+.06),
           ylim=(-1.07, .12), xticks=range(7))
    hs.legend_outside(fig)
    drawing(fig, "mound_strip", "The initially uniform strip maps to curved coordinate lines that crowd over the submerged mound.")

    def passage(ax, pair):
        profile, flow = pair
        _, x, z, bed = profile.T
        _, X, Z, u, w = flow.T
        ax.fill_between(x, -1.08, bed, color=hs.SAND)
        ax.fill_between(x, bed, z, color=hs.TEAL, alpha=.16)
        ax.axhline(0, color=hs.SLATE, lw=.8, ls=hs.DASHES[2])
        ax.plot(x, z, color=hs.NAVY, label="Surface", lw=1.7)
        ax.plot(x, bed, color=hs.OCHRE, label="Bed", lw=1.5, ls=hs.DASHES[3])
        ax.quiver(X, Z, u, w, color=hs.NAVY, pivot="middle", angles="xy", scale_units="xy",
                  scale=.18, width=.004, headwidth=3.6, headlength=4.5)
        ax.set(xlim=(0, 2*np.pi), ylim=(-1.08, .14), xticks=[0, 3, 6], yticks=[-1, -.5, 0])

    sequence("mound_passage", "A right-going disturbance crosses the mound. Arrows give the computed fluid velocity at fixed submerged points.",
             list(zip(groups("mound"), groups("flow"), strict=True)), (12, 24, 36), passage,
             lambda pair: seconds(pair[0]), "Position (m)", "Height (m)", height=2.17)

    t, power, work, energy = read("work").T
    fig, (a, b) = plt.subplots(1, 2, figsize=(hs.WIDTH, 2.66))
    a.axhline(0, color=hs.SLATE, lw=.7)
    for sign, color in [(1, hs.TEAL), (-1, hs.WINE)]:
        a.fill_between(t, power*1000, 0, where=power*sign > 0, color=color,
                       alpha=.19, interpolate=True)
    a.plot(t, power*1000, color=hs.NAVY)
    a.set_ylabel("Bed power (mW/m)")
    b.plot(t, energy*1000, color=hs.NAVY, label="Energy change")
    b.plot(t, work*1000, **hs.series(1), markevery=40, ms=4, label="Bed work")
    b.set_ylabel("Energy per span (mJ/m)")
    for ax in (a, b):
        ax.set(xlabel="Time (s)", xticks=[0, .25, .5, .75, 1])
    hs.legend_outside(fig)
    drawing(fig, "bed_exchange", "As the moving bed starts to extract power, the accumulated work and the change in energy decrease together.")


def forcing():
    cycles, _, gravity, eta, _, _ = read("drive").T
    fig, (a, b) = plt.subplots(2, 1, sharex=True, figsize=(hs.WIDTH, 3.25),
                               height_ratios=(1, 1.65))
    for n in range(11, 18):
        for ax in (a, b):
            ax.axvline(n, color=hs.MIST, lw=.6, ls=":")
    a.axhline(1, color=hs.MIST, lw=.7)
    a.plot(cycles, gravity, color=hs.OCHRE, ls=hs.DASHES[3], lw=1.45)
    a.set(ylabel="Gravity (m/s²)", yticks=[.75, 1, 1.25], ylim=(.66, 1.34))
    b.axhline(0, color=hs.SLATE, lw=.7)
    b.fill_between(cycles, 0, eta*1e6, color=hs.TEAL, alpha=.13)
    b.plot(cycles, eta*1e6, **hs.series(0), ms=4, markevery=24)
    b.set(ylabel="Elevation (µm)", xlabel="Forcing cycles", xticks=range(10, 19),
          xlim=(9.94, 18.06), yticks=[-2, -1, 0, 1, 2])
    drawing(fig, "forcing_clock", "At the origin the elevation switches sign at successive maxima of effective gravity. The response grows over four wave cycles.")

    profiles = groups("forced")

    def resonance(ax, frame):
        _, x, z = frame.T
        ax.axhline(0, color=hs.MIST, lw=.75)
        ax.fill_between(x, z*1e6, 0, color=hs.TEAL, alpha=.18)
        ax.plot(x, profiles[0][:, 2]*1e6, color=hs.WINE, ls=hs.DASHES[1], lw=1.3, label="Cycle 10")
        ax.plot(x, z*1e6, color=hs.NAVY, marker="o", markevery=[0, 64, 128],
                ms=4.2, mfc="white", lw=1.65, label="Driven wave")
        ax.set(xlim=(-.16, 2*np.pi+.16), ylim=(-2.55, 2.55),
               xticks=[0, 3, 6], yticks=[-2, -1, 0, 1, 2])

    sequence("faraday_growth", "The standing wave grows during eight forcing cycles. Fixed nodes separate antinodes oscillating in opposite directions.",
             profiles, (0, 42, 48), resonance, lambda r: f"Cycle {r[0, 0]:.2f}",
             "Position (m)", "Elevation (µm)")

    k, threshold, weak, strong = read("electric").T
    fig, (a, b) = plt.subplots(1, 2, figsize=(hs.WIDTH, 2.8))
    indices = np.flatnonzero(k == np.rint(k))
    a.plot(k, threshold, **hs.series(0), markevery=indices, ms=4)
    a.set(ylabel="Critical field (V/m)", ylim=(.97, 1.49), yticks=[1, 1.2, 1.4])
    b.axhline(0, color=hs.SLATE, lw=.75)
    b.fill_between(k, strong/k, 0, where=strong < 0, interpolate=True, color=hs.WINE, alpha=.17)
    for j, values, label in [(0, weak, "χ = 0.60"), (1, strong, "χ = 1.25")]:
        b.plot(k, values/k, **hs.series(j), ms=4, markevery=indices, label=label)
    b.set(ylabel="Restoring term  ω²/k  (m/s²)", yticks=[-.5, 0, 1, 2, 3])
    for ax in (a, b):
        ax.set(xlabel="Wavenumber (rad/m)", xticks=range(1, 5), xlim=(.45, 4.55))
    hs.legend_outside(b)
    drawing(fig, "electric_band", "The weakest critical field occurs at wavenumber two. Above threshold the restoring term changes sign between wavenumbers one and four.")


def operators():
    x, signal, bed, reference = read("pressure").T
    k, theory, measured = read("attenuation").T
    fig, (a, b) = plt.subplots(1, 2, figsize=(hs.WIDTH, 2.66))
    a.axhline(0, color=hs.MIST, lw=.7)
    a.plot(x, signal, color=hs.TEAL, ls=hs.DASHES[2], label="Hydrostatic estimate")
    a.plot(x, reference, color=hs.NAVY, label="Linear bed pressure")
    a.plot(x[::16], bed[::16], "s", ms=3.8, mfc="white", color=hs.WINE, label="Computed")
    a.set(xlabel="Position (m)", ylabel="Pressure (Pa)", xticks=[0, 3, 6])
    b.semilogy(k, theory, color=hs.NAVY)
    b.semilogy(k, measured, "s", color=hs.WINE, ms=4.4, mfc="white")
    b.set(xlabel="Wavenumber (rad/m)", ylabel="Peak pressure ratio",
          xticks=range(1, 8), yticks=[1, .1, .01, .001])
    hs.legend_outside(fig, ncol=3)
    drawing(fig, "bed_filter", "Linear pressure and computed dynamic pressure nearly agree at the bed. A shorter surface wavelength leaves a weaker pressure signal.")

    rows = groups("tangent")
    h = np.array([r[0, 0] for r in rows])
    errors = np.array([np.linalg.norm(r[:, 2:], axis=0) for r in rows])
    fig, ax = plt.subplots(figsize=(hs.WIDTH, 2.84))
    ax.axvline(1e-6, color=hs.SLATE, ls=":", label="Tutorial step", lw=1.2)
    for j, values, label in [(0, errors[:, 1], "Float64"), (1, errors[:, 0], "Float32")]:
        ax.loglog(h, values, **hs.series(j), markevery=3, ms=4, label=label)
    ax.set(xlabel="Perturbation size  h", ylabel="Relative tangent error",
           xlim=(2, 5e-11), xticks=10.0**np.arange(-10, 1, 2),
           yticks=10.0**np.arange(-12, 4, 3))
    ax.minorticks_off()
    hs.legend_outside(fig)
    drawing(fig, "tangent_window", "Reducing the perturbation first improves the difference quotient. Rounding reverses the trend sooner in single precision.")

    def modes(ax, frame):
        for j, col, label in [(0, 3, "Float64"), (1, 2, "Float32")]:
            ax.semilogy(frame[:, 1], frame[:, col], **hs.series(j), label=label, ms=3.6)
        ax.set(xlim=(-.55, 11.55), xticks=[0, 3, 6, 9, 11], ylim=(5e-15, 3e2),
               yticks=[1e-13, 1e-9, 1e-5, 1e-1, 1e2])
        ax.minorticks_off()

    def step(frame):
        value = -np.log10(frame[0, 0])
        return rf"$h = 10^{{{-value:g}}}$" if value else r"$h = 1$"

    sequence("tangent_modes", "Mode errors in a centred derivative check shrink and then grow as subtraction loses precision. Each error uses the norm of the full elevation tangent.",
             rows, (0, 20, 30), modes, step, "Fourier mode", "Scaled mode error", height=2.5)


if __name__ == "__main__":
    steep()
    bathymetry()
    forcing()
    operators()
