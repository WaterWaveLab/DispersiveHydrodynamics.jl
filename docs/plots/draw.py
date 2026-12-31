# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

"""Draw the measured wave profiles, edge diagnostics and tutorial sequences."""

import xml.etree.ElementTree as ET

import style
from style import hs, plt
from anim_helper import fig_to_rgb, save_gif
import numpy as np
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.text import Text
from PIL import Image


hs.configure(8.4, usetex=False, family="libertine")
plt.rcParams.update({
    "svg.hashsalt": "DispersiveHydrodynamics", "svg.fonttype": "path",
    "axes.titlesize": 8.5, "axes.titleweight": "bold", "axes.titlecolor": hs.NAVY,
    "axes.unicode_minus": True, "axes.formatter.use_mathtext": False,
    "xtick.labelsize": 8.1, "ytick.labelsize": 8.1, "legend.fontsize": 8.1,
    "legend.handlelength": 1.85, "legend.columnspacing": 1.15,
    "legend.handletextpad": .45, "axes.labelpad": 3.0,
    "figure.constrained_layout.h_pad": .055, "figure.constrained_layout.w_pad": .055,
    "figure.constrained_layout.wspace": .045, "figure.constrained_layout.hspace": .065,
    "path.simplify": False,
})


def read(key):
    """Read independent traces with empty cells only at their ends."""
    table = np.genfromtxt(style.docs / "data" / (key + ".csv"), names=True,
                          delimiter=",", encoding="utf8")
    data = {}
    for name in table.dtype.names:
        col = table[name]
        n = np.count_nonzero(np.isfinite(col))
        if n == 0 or not np.isfinite(col[:n]).all():
            raise ValueError((key, name, "nonfinite observation"))
        data[name] = col[:n]
    return data


def panels(height, rows=1, cols=2, **opts):
    return plt.subplots(rows, cols, figsize=(hs.WIDTH, height), dpi=135, **opts)


def line(ax, x, y, index=0, label=None, marker=None, **opts):
    spec = dict(color=hs.SERIES[index], ls=hs.DASHES[index], lw=1.25, label=label,
                marker=marker, ms=3.4, markerfacecolor="white", markeredgewidth=.85)
    spec.update(opts)
    return ax.plot(x, y, **spec)[0]


def dot(ax, x, y, index=2, label=None, **opts):
    return line(ax, [x], [y], index, label, ls="none", marker="o", zorder=6, **opts)


def keyline(fig, handles, ncol=None):
    fig.legend(handles=handles, ncol=ncol or len(handles), loc="outside upper center",
               borderaxespad=.2, borderpad=.25)


def type_sizes(fig):
    # Include the axes, legends, panel titles and every visible tick.
    texts = (t for t in fig.findobj(Text) if t.get_visible() and t.get_text().strip())
    return np.array([t.get_fontsize() for t in texts])


def save(fig, key, description):
    # The shared writer checks every label against the rendered curves and
    # other labels, then emits the portable SVG used by both editions.
    fig.canvas.draw()
    sizes = type_sizes(fig)
    style.save(fig, key, description)
    root = ET.parse(style.docs / "figures" / (key + ".svg")).getroot()
    width = float(root.get("viewBox").split()[2])
    printed = sizes * (72 * hs.WIDTH / width)
    if printed.min() < 7.8 or printed.max() > 9.0:
        raise ValueError((key, "printed type outside range", printed.min(), printed.max()))
    print(f"Checked {key}.svg, {printed.min():.2f} to {printed.max():.2f} pt.")


def hero():
    key = "hero_dsw_overview"
    d = read(key)
    fig, axes = panels(3.38, 3, 1, sharex=True)
    for ax, name, t in zip(axes, ("early", "middle", "late"), d["times"]):
        j = np.flatnonzero(d["time"] == t).item()
        left, right = d["harmonic"][j], d["solitary"][j]
        ax.axvspan(left, right, color=hs.PAPER)
        h = ax.axvline(left, color=hs.WINE, ls=hs.DASHES[1], lw=1.1, label="Harmonic edge")
        s = ax.axvline(right, color=hs.TEAL, ls=hs.DASHES[2], lw=1.4, label="Solitary edge")
        u = line(ax, d["x"], d[name], 0, "Simulated profile", lw=1.05)
        ax.set(ylabel=f"u at t = {t:g}", xlim=(-114, 83), ylim=(-.12, 2.14),
               yticks=(0, 1, 2), xticks=range(-100, 81, 20))
    axes[-1].set_xlabel("Distance from the initial step")
    keyline(fig, [u, h, s])
    save(fig, key, "A numerical KdV step spreads into a fan. The predicted boundaries "
         "move left at speed six and right at speed four, from a common origin.")


def bounded_wave(ax, x, u, lo, hi):
    ax.fill_between(x, lo, hi, color=hs.SAND)
    profile = line(ax, x, u, 0, "Local wave", lw=.9)
    limits = line(ax, x, lo, 1, "Envelope", lw=1.05)
    line(ax, x, hi, 1, lw=1.05)
    return profile, limits


def integrable():
    key = "kdv_nls_integrable"
    d = read(key)
    fig, (a, b) = panels(2.62)
    hs.panel(a, f"(a)  KdV at t = {d['times'][0]:g}")
    hs.panel(b, f"(b)  Defocusing NLS at t = {d['times'][1]:g}")
    u, env = bounded_wave(a, d["xi"], d["u"], d["low"], d["high"])
    bounded_wave(b, d["eta"], d["rho"], d["trough"], d["crest"])
    v = dot(b, d["vacuum"][0], 0, 2, "Vacuum limit", ms=4.5)
    a.set(xlabel="Similarity coordinate x/t", ylabel="Field u",
          xticks=range(-6, 5, 2), xlim=(-7, 5), ylim=(-.12, 2.15))
    b.set(xlabel="Similarity coordinate x/t", ylabel="Density ρ",
          xlim=(2, 11), ylim=(-.52, 9.55), yticks=(0, 3, 6, 9))
    keyline(fig, [u, env, v])
    save(fig, key, "The unit KdV step produces elevations. For the dark solitary fan "
         "from density nine to one the lower envelope reaches zero inside the fan.")


def scalar_edges():
    key = "el_fitting_models"
    d = read(key)
    fig, axes = panels(4.05, 2, 2)
    cases = (("BBM", "bbm", "ratio", "Transport ratio", d["limits"][0]),
             ("Conduit", "conduit", "area", "Area ratio", d["limits"][1]),
             ("Whitham", "whitham", "jump", "Step height", d["limits"][2]),
             ("Saturable NLS", "sat", "density", "Shelf density", d["limits"][4]))
    for ax, letter, (title, prefix, field, label, limit) in zip(
            axes.flat, "abcd", cases):
        hs.panel(ax, f"({letter})  {title}")
        x = d[field]
        if prefix != "sat":
            end = x[-1]
            ax.axvspan(limit, end, color=hs.SAND)
        boundary = ax.axvline(limit, color=hs.SLATE, ls=":", lw=1.05, label="Fit limit")
        left = line(ax, x, d[prefix+"_minus"], 0, "Left edge")
        right = line(ax, x, d[prefix+"_plus"], 1, "Right edge")
        ax.set(xlabel=label, ylabel="Speed", xlim=(min(x), max(max(x), limit)*1.02))
    b = axes[0, 0]
    b.set_xscale("log")
    b.set_xticks([.02, .05, .1, .25, .5, 1.], ["0.02", "0.05", "0.1", "0.25", "0.5", "1"])
    b.set_xticks([], minor=True)
    axes[1, 0].set_xticks([0, .05, .1, .15, .2, .25])
    axes[1, 0].set_xlim(0, .255)
    ax = axes[1, 1]
    black = d["limits"][3]
    event = dot(ax, black, np.interp(black, d["density"], d["sat_minus"]), 2,
                "Black soliton", ms=4.5)
    keyline(fig, [left, right, boundary, Patch(facecolor=hs.SAND, label="Formal fit"), event])
    save(fig, key, "Four pairs of edge speeds. The shaded extensions pass a loss of "
         "curvature or monotonicity. The black soliton precedes the saturation fold.")

def bore_models():
    key = "sgn_m3beta_favre"
    d = read(key)
    fig, ((a, b), (c, e)) = panels(4.2, 2)
    handles = []
    for ax, suffix, title in [(a, "minus", "(a)  Harmonic edge"),
                              (b, "plus", "(b)  Solitary edge")]:
        hs.panel(ax, title)
        for j, (name, text) in enumerate([("sgn", "Serre"), ("mod", "M3β")]):
            x, y = d["delta"], d[name+"_"+suffix]
            last = np.flatnonzero(d[name+"_ok"])[-1]
            # The profile is only formal once an edge condition fails.
            h = line(ax, x[:last+1], y[:last+1], j, text)
            if ax is a:
                handles.append(h)
            line(ax, x[last:], y[last:], j, ls=":", lw=1.25)
            dot(ax, x[last], y[last], j)
        ax.set(xlabel="Depth ratio", ylabel="Speed", xlim=(1, 1.71),
               xticks=[1., 1.2, 1.4, 1.6])
    handles.append(Line2D([], [], color=hs.SLATE, ls=":", label="Formal"))
    hs.panel(c, "(c)  Hydraulic and wall depths")
    hs.panel(e, "(d)  Excess of the wall estimate")
    for name, index, text, symbol in [("jump", 2, "Jump", "D"), ("wall", 3, "Wall", "^")]:
        handles.append(line(c, d["Fr"], d[name], index, text, marker=symbol, lw=1.05))
    e.axhline(0, color=hs.MIST, lw=.9)
    line(e, d["Fr"], 100*(d["wall"]-d["jump"]), 3, marker="^")
    for ax in (c, e):
        ax.set(xlabel="Front Froude number", xticks=[1.1, 1.2, 1.3, 1.4])
    c.set_ylabel("Depth ratio")
    e.set_ylabel("Ratio difference × 100")
    keyline(fig, handles)
    save(fig, key, "For Serre and modified bores open circles mark the last sampled "
         "admissible fit. The wall estimate of the shelf exceeds the jump estimate, "
         "with a growing difference at larger front Froude number.")


def nonconvex():
    key = "nonconvex_kawahara_capillary"
    d = read(key)
    fig, (a, b) = panels(2.73)
    hs.panel(a, "(a)  Kawahara front speeds")
    hs.panel(b, "(b)  Inflection in water waves")
    gnl, _, fold, travel = d["thresholds"]
    a.axvspan(gnl, travel, color=hs.SAND)
    for name, i, label in (("harmonic", 0, "Harmonic"), ("solitary", 1, "Solitary")):
        ok = d["delta"] <= gnl
        line(a, d["delta"][ok], d[name][ok], i, label)
        formal = (d["delta"] >= gnl) & (d["delta"] <= fold)
        line(a, d["delta"][formal], d[name][formal], i, ls=":", lw=1.1)
    line(a, d["jump"], d["speed"], 2, "Front", marker="o", markevery=14)
    a.set(xlim=(0, 1.2), ylim=(-.68, .04), xlabel="Normalized jump Δ", ylabel="Speed",
          xticks=(0., .25, .58, .9, 1.2))
    for name, i, label in (("euler", 3, "Euler"), ("kawahara", 4, "Fifth order")):
        line(b, d["bond"], d[name], i, label)
    b.set(xlabel="Bond number", ylabel="Inflection wavenumber", xlim=(.2, 1/3),
          xticks=[.2, .24, .28, .32], ylim=(0., 1.34))
    handles = [h for ax in (a, b) for h in ax.get_legend_handles_labels()[0]]
    keyline(fig, handles)
    save(fig, key, "The shaded crossover starts at a jump of one quarter. Dotted "
         "extensions end at the algebraic fold. The separate travelling branch "
         "uses the periodic variance. The two inflection scales approach each "
         "other near one third.")


def internal():
    key = "gardner_mcc_nonconvex_flux"
    d = read(key)
    fig, (a, b) = panels(2.7)
    hs.panel(a, f"(a)  Gardner double bore at t = {d['time'][0]:g}")
    hs.panel(b, "(b)  Two-layer bore into depth 0.25")
    a.axvline(d["edges"][1], color=hs.SLATE, ls=":", lw=.95)
    wave, limits = bounded_wave(a, d["xi"], d["u"], d["lower"], d["upper"])
    a.set(xlabel="Similarity coordinate x/t", ylabel="Field u", xlim=(-8.5, 4),
          xticks=range(-8, 5, 2), ylim=(-1.18, 2.2))
    # The solitary side changes from the faster to the slower edge.
    for i, (name, symbol) in enumerate([("low", "o"), ("high", "s")]):
        for side in ("minus", "plus"):
            harmonic = (side == "minus") == (name == "low")
            line(b, d["h"], d[name+"_"+side], 2+i, marker=symbol, markevery=(5, 12),
                 ls="-" if harmonic else hs.DASHES[1], lw=1.15)
    b.set(xlabel="Left depth fraction", ylabel="Speed", ylim=(.38, .54),
          xticks=[.25, .27, .29, .31])
    tau = [Line2D([], [], color=hs.SERIES[2+i], ls="none", marker=m, mfc="white",
                  label=f"τ = {v}") for i, (m, v) in enumerate([("o", "0.05"), ("s", "0.09")])]
    edges = [Line2D([], [], color=hs.SLATE, ls=hs.DASHES[i], label=label)
             for i, label in enumerate(("Harmonic", "Solitary"))]
    keyline(fig, [wave, limits, *tau, *edges])
    save(fig, key, "A partial trigonometric wave joins a cnoidal wave at the dotted "
         "line. In the internal bore the faster edge is solitary at low tension "
         "and harmonic at high tension.")


def stability():
    key = "djordjevic_redekopp_diagram"
    d = read(key)
    fig, (a, b) = panels(2.85)
    hs.panel(a, "(a)  Lower boundaries")
    hs.panel(b, "(b)  Full carrier range")
    handles = []
    for j, label in enumerate(["First zero", "Curvature", "Wilton", "Long wave", "Upper zero"]):
        x, y = (d["kh1"], d["c1"]) if j == 0 else (d["kh"], d[f"c{j+1}"])
        if j == 0:
            # Curve one terminates at the gravity limit z = 0.
            x, y = np.r_[x, d["critical"][0]], np.r_[y, 0.]
        for ax in (a, b):
            if ax is a and j == 4:
                continue
            h = line(ax, x, y, j, f"{j+1}  {label}", lw=1.14, marker=hs.MARKERS[j],
                     markevery=(27+j*10, 98), ms=3.3)
        handles.append(h)
    dot(a, d["critical"][0], 0, 0, ms=4.2)
    for ax in (a, b):
        ax.set(xlabel="Relative depth kh", ylabel="Carrier parameter z",
               xlim=(.15, 3.5), xticks=np.arange(.5, 3.6, .5))
    a.set(ylim=(-.025, .56), yticks=np.arange(0, .51, .1))
    b.set(ylim=(-.08, 5.))
    keyline(fig, handles)
    save(fig, key, "The five Djordjević and Redekopp boundaries separate nonlinear "
         "zeros, stationary group velocity and two resonances. The lower nonlinear "
         "zero reaches the gravity axis at the Benjamin–Feir threshold.")


def phenomena():
    key = "soliton_shoaling_pde"
    d = read(key)
    fig = plt.figure(figsize=(hs.WIDTH, 4.05), dpi=135)
    grid = fig.add_gridspec(2, 2, height_ratios=[1.25, 1], hspace=.07, wspace=.07)
    a, b, c = [fig.add_subplot(region) for region in (grid[0, 0], grid[0, 1], grid[1, :])]
    hs.panel(a, "(a)  KdV across a unit rise")
    a.axvspan(0, d["threshold"][0], color=hs.SAND)
    a.axvline(d["threshold"][0], ls=":", color=hs.SLATE, lw=1.)
    line(a, d["incident"], d["outgoing"])
    a.set(xlabel="Incident height", ylabel="Transmitted height", xlim=(0, 3),
          ylim=(-.08, 1.08), xticks=range(4))
    hs.panel(b, "(b)  Shoaling from unit depth")
    peak = line(b, d["depth"], d["peak"], 0, "Leading height")
    bg = line(b, d["depth"], d["background"], 1, "Background")
    b.set(xlabel="Local depth", ylabel="Ratio to the initial step", xlim=(1, .5))
    keyline(fig, [Patch(facecolor=hs.SAND, label="Trapping"), peak, bg])
    hs.panel(c, "(c)  Finite-time discrepancy from the predicted edges")
    y = np.arange(4)
    errors = 100*d["pde_relative"]
    c.hlines(y, 0, errors, color=hs.MIST, lw=1.5)
    line(c, errors, y, 2, marker="o", ls="none", ms=4.2)
    c.set_yticks(y, ["KdV", "BBM", "Kawahara", "Benjamin–Ono"])
    c.set(xlim=(0, 25), ylim=(3.52, -.5), xlabel="Larger speed error as a percentage of fan width")
    save(fig, key, "The KdV pulse needs height above two to cross a unit rise. On a "
         "gentle slope the leading amplitude grows faster than the background. "
         "The largest finite-time discrepancy is in the Benjamin–Ono run.")


MAIN = (hero, integrable, scalar_edges, bore_models, nonconvex, internal, stability, phenomena)

# Each scene has one set of physical coordinates. The animated and printed
# versions differ only in layout and in which measured frames they show.
def bbm_scene(ax, d, j):
    use = d["frame"] == j+1
    t = d["time"][use][0]
    left, right = d["harmonic"][j], d["solitary"][j]
    ax.axvspan(left, right, color=hs.PAPER)
    ax.axvline(left, color=hs.WINE, ls=hs.DASHES[1], lw=1.25)
    ax.axvline(right, color=hs.TEAL, ls=hs.DASHES[2], lw=1.4)
    line(ax, d["x"][use], d["value"][use], lw=1.)
    ax.set(xlabel="Distance from the initial step", ylabel="Field u",
           xlim=(-40, 360), ylim=(-.06, 1.04), xticks=(0, 100, 200, 300),
           yticks=(0, .25, .5, .75, 1))
    return f"BBM at t = {t:g}"


def serre_scene(ax, d, j):
    # Both edges tend to the long-wave speed at the zero jump.
    for row, name in [(1, "sgn"), (0, "mod")]:
        sm = d[name+"_minus"][j]
        sp = d[name+"_plus"][j]
        regular = bool(d[name+"_ok"][j])
        ax.plot([sm, sp], [row, row], color=hs.TEAL if regular else hs.SLATE,
                lw=1.65, ls="-" if regular else ":")
        line(ax, [sp], [row], 1, marker="s", ls="none", ms=6, markeredgewidth=1.25)
        dot(ax, sm, row, 0, ms=4.1, markeredgewidth=1.25)
    ax.set(xlabel="Fitted speed", xlim=(.67, 1.54), ylim=(-.55, 1.55),
           xticks=(.7, .9, 1.1, 1.3, 1.5))
    ax.set_yticks([0, 1], ["M3β", "Serre"])
    return f"Depth ratio Δ = {d['delta'][j]:.3f}"


def capillary_scene(ax, d, j):
    use = d["frame"] == j+1
    B = d["Bo"][use][0]
    ax.axhline(0, color=hs.SLATE, lw=.8, ls=":")
    for i, name in enumerate(("water", "poly")):
        line(ax, d["k"][use], d[name][use], i)
    ax.set(xlabel="Wavenumber k", ylabel="Curvature of ω", xlim=(0, 1.15),
           ylim=(-.115, .485), xticks=(0, .25, .5, .75, 1.), yticks=(-.1, 0, .2, .4))
    label = "1/3" if B == 1/3 else f"{B:.3f}"
    return "Bond number " + label


def gravity_scene(ax, d, j):
    kh = d["kh"]
    ax.axhline(0, color=hs.SLATE, ls=":", lw=.8)
    ax.axvline(d["threshold"][0], color=hs.TEAL, ls=hs.DASHES[2], lw=1.15)
    for index, name in enumerate(("fixed", "induced")):
        y = d[name]
        ax.plot(kh, y, color=hs.MIST, ls=hs.DASHES[index], lw=1.)
        line(ax, kh[:j+1], y[:j+1], index)
        dot(ax, kh[j], y[j], index, ms=4.1, markeredgewidth=1.1)
    ax.set(xlabel="Relative depth kh", ylabel="Gravity coefficient", xlim=(.75, 2.06),
           ylim=(-2.25, 3.), xticks=(.8, 1.1, 1.4, 1.7, 2), yticks=(-2, -1, 0, 1, 2, 3))
    status = "unstable" if d["induced"][j] > 0 else "stable"
    return f"Carrier at kh = {kh[j]:.2f}   ·   {status}"


def soliton_scene(ax, d, j):
    use = d["frame"] == j+1
    for i, name in enumerate(("incoming", "outgoing")):
        line(ax, d["x"][use], d[name][use], i)
    ax.set(xlabel="Distance from each crest", ylabel="Excess over the mean",
           xlim=(-8, 8), ylim=(-.14, 3.45), xticks=(-8, -4, 0, 4, 8), yticks=(0, 1, 2, 3))
    status = "transmitted" if d["output"][j] > 0 else "trapped"
    return f"Incident height {d['input'][j]:.3f}   ·   {status}"


def keys(labels):
    return [Line2D([], [], color=hs.SERIES[i], ls=hs.DASHES[i], label=name, lw=1.25)
            for i, name in enumerate(labels)]


def bore_keys():
    return [Line2D([], [], color=hs.NAVY, marker="o", ls="none", mfc="white", label="Harmonic"),
            Line2D([], [], color=hs.WINE, marker="s", ls="none", mfc="white", label="Solitary"),
            Line2D([], [], color=hs.TEAL, ls="-", label="Admissible"),
            Line2D([], [], color=hs.SLATE, ls=":", label="Formal")]


def animate(stem, scene, labels, samples, caption):
    key = f"tut_{stem}_anim"
    d = read(key)
    indices = np.unique(d["frame"])
    if not np.array_equal(indices, np.arange(1, 26)) or len(set(samples)) != 4:
        raise ValueError((key, "incomplete sequence"))
    legend = bore_keys if scene is serre_scene else lambda: keys(labels)
    fig, axes = panels(4.1, 2)
    keyline(fig, legend())
    for ax, j in zip(axes.flat, samples):
        title = scene(ax, d, j)
        hs.panel(ax, title)
    save(fig, key, caption)

    # Hold the axes and pixel scale fixed to avoid moving tick labels.
    frames = []
    for j in range(len(indices)):
        fig = plt.figure(figsize=(hs.WIDTH, 2.95), dpi=115, layout="none")
        ax = fig.add_axes([.123, .185, .848, .568])
        hs.panel(ax, scene(ax, d, j), pad=6)
        fig.legend(handles=legend(), ncol=len(labels), loc="upper center",
                   bbox_to_anchor=(.5, .98))
        problems = hs.check_overlaps(fig)
        if problems:
            raise ValueError((key, j+1, problems))
        sizes = type_sizes(fig)
        if sizes.min() < 7.8 or sizes.max() > 9:
            raise ValueError((key, j+1, "invalid frame type size"))
        frames.append(fig_to_rgb(fig))
        plt.close(fig)
    path = style.docs / "figures" / (key + ".gif")
    save_gif(frames, path, fps=8, end_hold_ms=750, max_colors=80)
    with Image.open(path) as gif:
        if gif.n_frames != len(indices) or gif.info.get("loop") != 0:
            raise ValueError((path, "incomplete or non-looping GIF"))
    print(f"Checked {len(indices)} frames of {path.name} ({path.stat().st_size} bytes).")


MOVIES = [
    ("el_fitting", bbm_scene, ("BBM simulation", "Harmonic edge", "Solitary edge"),
     (0, 8, 16, 24), "The BBM profile at four times between zero and 240 spreads "
     "between the predicted harmonic and solitary rays."),
    ("sgn_m3beta_bores", serre_scene, ("Harmonic", "Solitary", "Admissible", "Formal"),
     (4, 8, 14, 24), "Each segment spans the two fitted speeds at one depth ratio. "
     "The modified bore loses admissibility at a smaller ratio than the classical one."),
    ("nonconvex_capillary", capillary_scene, ("Euler dispersion", "Kawahara expansion"),
     (0, 12, 19, 24), "The positive curvature zero approaches the origin as the Bond "
     "number increases toward one third. A fifth-order expansion loses accuracy at larger k."),
    ("averaged_lagrangian", gravity_scene, ("Fixed mean", "Induced mean", "Gravity threshold"),
     (0, 8, 12, 24), "As the relative depth increases only the coefficient including "
     "the induced mean changes sign at the gravity threshold."),
    ("soliton_dsw_tunneling", soliton_scene, ("Incoming pulse", "Outgoing pulse"),
     (2, 14, 18, 24), "Crest-centred excesses on the two sides of a unit rise. An "
     "incoming amplitude above two produces a transmitted KdV pulse."),
]


if __name__ == "__main__":
    for draw in MAIN:
        draw()
    for job in MOVIES:
        animate(*job)

