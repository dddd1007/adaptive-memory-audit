"""Render the four JXE figures and check their print grayscale encodings."""
from __future__ import annotations

import json
from decimal import ROUND_HALF_UP, Decimal
from itertools import combinations
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch
from matplotlib.path import Path as PlotPath
from matplotlib.ticker import FixedLocator, FuncFormatter
import numpy as np
import pandas as pd
from PIL import Image

JXE_ROOT = Path(__file__).resolve().parents[1]
FIG_DIR = JXE_ROOT / "figures"
GRAY_DIR = FIG_DIR / "grayscale_preview"
_CLOSED_LOOP = JXE_ROOT.parent / "closed_loop_audit"
if _CLOSED_LOOP.exists():
    OUT_JULIA = _CLOSED_LOOP / "outputs_julia"
    LEGACY_OUT = _CLOSED_LOOP / "studies" / "legacy_certification" / "outputs"
elif (JXE_ROOT / "baseline_outputs").exists():
    OUT_JULIA = JXE_ROOT / "baseline_outputs"
    LEGACY_OUT = JXE_ROOT / "baseline_outputs" / "legacy_certification"
else:
    WORK_CURRENT = JXE_ROOT.parent / "current"
    OUT_JULIA = WORK_CURRENT / "outputs_julia"
    LEGACY_OUT = WORK_CURRENT / "studies" / "legacy_certification" / "outputs"

WIDTH = 6.4
DPI = 450
INK = "#171717"
BLUE = "#12537F"
ORANGE = "#C25934"
LIGHT_ORANGE = "#C77B58"
GUIDE = "#B5B5B5"
DASH = (0, (4, 2.5))

plt.rcParams.update({
    "font.family": "serif",
    "font.serif": ["Times New Roman", "DejaVu Serif"],
    "mathtext.fontset": "stix",
    "font.size": 9,
    "axes.titlesize": 10,
    "axes.labelsize": 9.5,
    "axes.linewidth": 0.75,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "xtick.labelsize": 9,
    "ytick.labelsize": 9,
    "legend.fontsize": 8.5,
    "figure.facecolor": "white",
    "savefig.bbox": None,
    "pdf.fonttype": 42,
    "svg.fonttype": "path",
    "text.color": INK,
    "axes.labelcolor": INK,
})


def proportion(value, places=2):
    """Format a bounded proportion with APA leading-zero rules."""
    rounded = Decimal(str(value)).quantize(Decimal(1).scaleb(-places), rounding=ROUND_HALF_UP)
    return f"{rounded:.{places}f}".removeprefix("0")


def set_ticks(axis, ticks, bounded=False):
    axis.set_major_locator(FixedLocator(ticks))
    if bounded:
        axis.set_major_formatter(FuncFormatter(lambda value, _: proportion(value)))


def panel_title(ax, text):
    ax.set_title(text, loc="left", fontweight="bold", pad=9)


def note(fig, text, x=0.5, y=0.016):
    fig.text(x, y, text, ha="center", va="bottom", fontsize=8.5)


def gray_value(color):
    return Image.new("RGB", (1, 1), color).convert("L").getpixel((0, 0))


def save_all_formats(fig, stem, comparisons):
    """Export the fixed-size canvas and verify grayscale using the actual PNG."""
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    bounds = fig.get_tightbbox(renderer)
    width, height = fig.get_size_inches()
    if not (0 <= bounds.x0 < bounds.x1 <= width and 0 <= bounds.y0 < bounds.y1 <= height):
        raise ValueError(f"{stem}: artist bounds {bounds.extents} exceed the figure canvas")

    FIG_DIR.mkdir(exist_ok=True)
    GRAY_DIR.mkdir(exist_ok=True)
    for suffix in ("pdf", "svg", "png"):
        fig.savefig(FIG_DIR / f"{stem}.{suffix}", dpi=DPI)
    plt.close(fig)

    with Image.open(FIG_DIR / f"{stem}.png") as rgb:
        if rgb.width != round(WIDTH * DPI) or any(abs(dpi - DPI) > 0.1 for dpi in rgb.info["dpi"]):
            raise ValueError(f"{stem}: incorrect PNG width or resolution")
        gray = rgb.convert("L")
    gray.save(GRAY_DIR / f"{stem}_grayscale.png", dpi=(DPI, DPI))

    histogram = gray.histogram()
    rendered_checks = {}
    for name, colors in comparisons.items():
        levels = {label: gray_value(color) for label, color in colors.items()}
        minimum_gap = min(abs(first - second) for first, second in combinations(levels.values(), 2))
        present = all(histogram[level] > 0 for level in levels.values())
        if minimum_gap < 35 or not present:
            raise ValueError(f"{stem}: insufficient grayscale separation in {name}: {levels}")
        rendered_checks[name] = {
            "gray_levels": levels,
            "minimum_gap": minimum_gap,
            "levels_present_in_png": present,
        }
    return {
        "figure": stem,
        "inches": [round(width, 3), round(height, 3)],
        "pixels": list(gray.size),
        "dpi": DPI,
        "grayscale_mode": gray.mode,
        "grayscale_range": list(gray.getextrema()),
        "series_contrast": rendered_checks,
    }


def build_figure1_decision_audit():
    fig = plt.figure(figsize=(WIDTH, 4.65))
    ax = fig.add_axes((0.039, 0.025, 0.922, 0.95))
    ax.set(xlim=(0, 100), ylim=(0, 100))
    ax.set_axis_off()
    latent_fill = "#D9D9D9"

    def node(x, y, width, title, symbol, latent=False):
        ax.add_patch(FancyBboxPatch(
            (x - width / 2, y - 5.1), width, 10.2,
            boxstyle="round,pad=0,rounding_size=0.9",
            facecolor=latent_fill if latent else "white", edgecolor=INK,
            linestyle=DASH if latent else "-", linewidth=1.05, zorder=3,
        ))
        ax.text(x, y + 1.8, title, ha="center", va="center", fontsize=8.3,
                fontweight="bold", zorder=4)
        ax.text(x, y - 2.0, symbol, ha="center", va="center", fontsize=8.9, zorder=4)

    def arrow(start, end, dashed=False, via=()):
        if via:
            route = {"path": PlotPath([start, *via, end])}
        else:
            route = {"posA": start, "posB": end, "shrinkA": 0.8, "shrinkB": 0.8}
        ax.add_patch(FancyArrowPatch(
            **route, arrowstyle="-|>", mutation_scale=9, color=INK,
            linestyle=DASH if dashed else "-", linewidth=1.05, zorder=2,
        ))

    node(54, 90, 23, "Unrecorded Context", r"$U_t$", latent=True)
    node(83, 90, 23, "Learner Latent State", r"$X_t^L$", latent=True)
    node(11, 66, 21, "System Belief", r"$X_t^S \in H_t$")
    node(35, 66, 21, "Planned Action", r"$P_t = \pi_\psi(X_t^S,H_t)$")
    node(59, 66, 21, "Enacted Action", r"$E_t$")
    node(83, 66, 21, "Proximal Response", r"$Y_{t+1}$, logged if $R_t=1$")
    node(83, 42, 22, "Observation Gate", r"$R_t \in \{0,1\}$")
    node(52, 42, 29, "Logged Opportunity", r"$(E_t, R_t, Y_{t+1}^{\mathrm{obs}})$")
    node(11, 42, 21, "Updated History", r"$H_{t+1}$")

    for start, end in [
        ((21.5, 66), (24.5, 66)), ((45.5, 66), (48.5, 66)), ((69.5, 66), (72.5, 66)),
        ((83, 84.9), (83, 71.1)), ((72, 42), (66.5, 42)), ((37.5, 42), (21.5, 42)),
        ((59, 60.9), (55, 47.1)), ((78, 60.9), (63, 47.1)), ((11, 47.1), (11, 60.9)),
    ]:
        arrow(start, end)
    arrow((52, 84.9), (56, 71.1), dashed=True)
    arrow((63, 84.9), (76, 71.1), dashed=True)
    arrow((94.5, 90), (94, 42), dashed=True, via=((98, 90), (98, 42)))
    ax.text(13.1, 54, r"Belief at $t+1$", va="center", fontsize=8.5)

    ax.hlines(32.5, 0.5, 99.5, color=GUIDE, linewidth=0.65)
    ax.text(0.5, 29.7, "Box styles", weight="bold", fontsize=8.5, va="center")
    ax.text(44.5, 29.7, "Arrow styles", weight="bold", fontsize=8.5, va="center")
    for y, label, latent in [(25.4, "Recorded or exportable variable", False),
                             (21, "Unobserved state or context", True)]:
        ax.add_patch(FancyBboxPatch(
            (0.6, y - 1.05), 3.5, 2.1, boxstyle="square,pad=0",
            facecolor=latent_fill if latent else "white", edgecolor=INK,
            linestyle=DASH if latent else "-", linewidth=0.85,
        ))
        ax.text(5.4, y, label, va="center", fontsize=8.4)
    arrow((44.5, 25.4), (49.7, 25.4))
    arrow((44.5, 21), (49.7, 21), dashed=True)
    ax.text(51, 25.4, "Policy, causal, or recording path", fontsize=8.4, va="center")
    ax.text(51, 21, "Unrecorded confounding or state-dependent observation",
            fontsize=8.1, va="center")

    ax.hlines([16.4, 11.6, 0.9], 0.5, 99.5, color=GUIDE, linewidth=0.65)
    columns = [25, 42.5, 59.5, 76.5, 93]
    for x, symbol in zip(columns, [r"$X_t^L$", r"$X_t^S$", r"$P_t$", r"$E_t$", r"$Y_{t+1}$"]):
        ax.text(x, 14, symbol, ha="center", va="center", fontsize=8.8)
    rows = [
        (8.8, "Spaced Retrieval", ["memory strength", "scheduler belief", "scheduled interval",
                                  "elapsed delay", "next-review failure"]),
        (3.7, "Adaptive Tutor", ["skill mastery", "tutor belief", "target difficulty",
                                 "delivered difficulty", "item error"]),
    ]
    for y, name, fields in rows:
        ax.text(0.5, y, name, va="center", weight="bold", fontsize=8.1)
        for x, field in zip(columns, fields):
            ax.text(x, y, field, ha="center", va="center", fontsize=8.1)

    return save_all_formats(fig, "figure1_decision_audit", {
        "node_tones": {"outline": INK, "latent_fill": latent_fill, "recorded_fill": "#FFFFFF"},
    })


def build_figure2_analytic_prediction():
    fig, axes = plt.subplots(1, 2, figsize=(WIDTH, 3.32))
    fig.subplots_adjust(left=0.108, right=0.976, bottom=0.265, top=0.88, wspace=0.29)
    panels = [
        ("spaced", "Spaced-Retrieval Scheduler", (-0.29, 0.33), [-0.2, 0, 0.2]),
        ("tutor", "Adaptive Mastery Tutor", (-0.36, 1.05), [-0.25, 0, 0.25, 0.50, 0.75, 1.00]),
    ]
    styles = {
        "truth": dict(color=INK, ls="--", marker="o", mfc="white",
                      label="Generating conditional truth", zorder=5),
        "prediction": dict(color=BLUE, ls="-.", marker="^", mfc=BLUE,
                           label="First-order sorting prediction", zorder=3),
        "estimate": dict(color=ORANGE, ls="-", marker="s", mfc=ORANGE,
                         label="Simulated marginal mean", zorder=4),
    }
    adaptivity = [0, 0.4, 0.7, 1.0]
    offsets = {"truth": 0, "prediction": -0.025, "estimate": 0.025}
    for label, ax, (architecture, title, ylim, yticks) in zip("AB", axes, panels):
        data = pd.read_csv(OUT_JULIA / f"observational_replications_{architecture}.csv")
        data = data.loc[data["estimator"].eq("marginal")]
        means = data.groupby("adaptivity")[list(styles)].mean().loc[adaptivity]
        ax.axhline(0, color=GUIDE, ls=":", lw=0.85)
        for key, style in styles.items():
            ax.plot(means.index + offsets[key], means[key], lw=1.45, ms=5.3, mew=1.0, **style)

        focal = means.loc[0.7]
        ax.annotate(f"{focal['truth']:.3f}", (0.7, focal["truth"]),
                    xytext=(0, 9), textcoords="offset points", ha="center", color=INK)
        ax.annotate(f"{focal['estimate']:.3f}", (0.7 + offsets["estimate"], focal["estimate"]),
                    xytext=(0, -9), textcoords="offset points", ha="center", va="top", color=INK)
        panel_title(ax, f"({label}) {title}")
        ax.set(xlim=(-0.065, 1.065), ylim=ylim, xlabel=r"Policy adaptivity ($a$)")
        ax.set_xticks(adaptivity, labels=["0.00", "0.40", "0.70", "1.00"])
        set_ticks(ax.yaxis, yticks)

    axes[0].set_ylabel("Standardized action coefficient")
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="lower center", bbox_to_anchor=(0.5, 0.052),
               ncols=3, frameon=False, columnspacing=1.15, handlelength=2.5)
    note(fig, "Prediction and marginal series are offset horizontally for clarity.", y=0.015)
    return save_all_formats(fig, "figure2_analytic_prediction", {
        "slope_series": {style["label"]: style["color"] for style in styles.values()},
    })


def build_figure3_multiperiod_adjustment():
    data = pd.read_csv(JXE_ROOT / "sim_extensions" / "outputs" / "ext_c_summary.csv")
    data = data.set_index(["architecture", "intercept", "reliability", "estimator"]).sort_index()
    if not data.index.is_unique:
        raise ValueError("Extension C summary has duplicate condition and estimator rows")
    fig = plt.figure(figsize=(WIDTH, 6.84))
    cover = fig.add_axes((0.34, 0.628, 0.61, 0.302))
    means = fig.add_axes((0.34, 0.154, 0.61, 0.317))

    # Rows run from rare to moderate within each architecture.
    conditions = [
        (arch, intercept, risk, reliability)
        for arch, risks in [
            ("spaced", [(-2.4, "Rare"), (-1.0, "Moderate")]),
            ("tutor", [(2.0, "Rare"), (0.35, "Moderate")]),
        ]
        for intercept, risk in risks
        for reliability in (0.90, 0.60)
    ]
    row_y = np.array([8.6, 7.6, 6.6, 5.6, 3.8, 2.8, 1.8, 0.8])
    coverage_styles = [
        ("reconstructed_history", "Symmetric history reconstruction", BLUE, "o", "white", -0.15, DASH),
        ("policy_log", "Logged plan", LIGHT_ORANGE, "s", LIGHT_ORANGE, 0.15, "-"),
    ]
    reference = cover.axvline(0.95, color=GUIDE, ls=":", lw=1.35, label="Nominal .95")
    coverage_handles = []
    cover.axhline(4.7, color="#DEDEDE", lw=0.65)
    for key, label, color, marker, face, offset, linestyle in coverage_styles:
        rows = pd.DataFrame([data.loc[(arch, intercept, rel, key)]
                             for arch, intercept, _, rel in conditions])
        values = rows["coverage_unconditional"].to_numpy()
        errors = 1.96 * rows["coverage_unconditional_mcse"].to_numpy()
        bars = cover.errorbar(values, row_y + offset, xerr=errors, fmt=marker,
                              color=color, mfc=face, mec=INK, mew=0.7, ms=4.2,
                              capsize=2.7, elinewidth=1.25, label=label)
        bars[2][0].set_linestyle(linestyle)
        coverage_handles.append(Line2D([], [], color=color, ls=linestyle, lw=1.25,
                                       marker=marker, mfc=face, mec=INK, mew=0.7,
                                       ms=4.2, label=label))
        if key == "reconstructed_history":
            for index in (3, 7):
                cover.annotate(proportion(values[index], 3),
                               (values[index] + errors[index], row_y[index] + offset),
                               xytext=(6, 0), textcoords="offset points", va="center",
                               fontsize=9, fontweight="bold")

    cover.set_yticks(row_y, [f"{risk}   {proportion(rel)}" for _, _, risk, rel in conditions])
    cover.tick_params(axis="y", length=0, pad=6)
    cover.text(-0.018, 1.01, "Failure   Reliability", transform=cover.transAxes,
               fontsize=8.4, ha="right", va="bottom")
    for name, y in [("Spaced", 7.1), ("Tutor", 2.3)]:
        cover.text(-0.45, y, name, transform=cover.get_yaxis_transform(),
                   fontsize=9.5, weight="bold", va="center")
    cover.set(xlim=(-0.04, 1.03), ylim=(0.05, 9.35),
              xlabel="Unconditional coverage of the full-state conditional slope")
    cover.set_xticks([0, 0.25, 0.50, 0.75, 0.95, 1], ["0", ".25", ".50", ".75", ".95", "1"])
    fig.legend(handles=[*coverage_handles, reference],
               loc="center", bbox_to_anchor=(0.55, 0.55), ncols=3, frameon=False,
               columnspacing=1.25, handlelength=2.2)

    estimator_labels = {
        "marginal": "Marginal",
        "reconstructed_history": "Analyst Recon",
        "recorded_belief": "Recorded Belief",
        "policy_log": "Logged Plan",
        "ipw_known": "IPW Known",
        "ipw_estimated": "IPW Estimated",
        "oracle_state": "Oracle State",
    }
    focal = data.loc[("tutor", 0.35, 0.60), :].reindex(estimator_labels)
    outcome_rate = focal["mean_outcome_rate"].iloc[0]
    truth = focal["mean_truth_conditional"].iloc[0]
    zla = focal["mean_zla_benchmark"].iloc[0]
    fig.text(0.34, 0.505, "(B) Tutor Estimator Means", fontsize=10,
             fontweight="bold", va="bottom")
    fig.text(0.34, 0.481, f"Moderate failure ({outcome_rate:.1%}), reliability .60",
             fontsize=8.5, va="bottom")
    means.axvline(truth, color=INK, lw=1.25, label=f"Full-state conditional truth ({truth:.3f})")
    means.axvline(zla, color="#777777", lw=1.25, ls="--",
                  label=f"ZLA attenuated benchmark ({zla:.3f})")
    y = np.arange(len(estimator_labels))[::-1]
    estimates = focal["mean_estimate"].to_numpy()
    mean_mcse = focal["empirical_sd"] / np.sqrt(focal["n_valid"])
    means.errorbar(estimates, y, xerr=1.96 * mean_mcse, fmt="o", color=BLUE,
                   mec=INK, mew=0.65, ms=3.9, elinewidth=1.15, capsize=2.0)
    for key in ("ipw_known", "ipw_estimated"):
        row = focal.loc[key]
        means.text(0.39, y[list(estimator_labels).index(key)],
                   f"ESS={row['mean_ess_trunc']:.1f}, df={row['mean_df']:.1f}",
                   va="center", fontsize=8.6)

    means.set_yticks(y, [f"{label} ({mean:.3f})"
                         for label, mean in zip(estimator_labels.values(), estimates)])
    means.tick_params(axis="y", length=0, pad=6)
    means.set(xlim=(0, 0.96), ylim=(-0.6, 6.6), xlabel="Mean standardized action coefficient")
    set_ticks(means.xaxis, [0, 0.2, 0.4, 0.6, 0.8])
    panel_title(cover, "(A) Eight-Period Adjustment Coverage")
    fig.legend(*means.get_legend_handles_labels(), loc="center", bbox_to_anchor=(0.53, 0.076),
               ncols=2, frameon=False, columnspacing=1.3, handlelength=2.3)
    note(fig, r"Error bars show $\pm 1.96 \times$ MCSE." "\n"
         "ESS is post-truncation Kish ESS. df is mean Satterthwaite degrees of freedom.")
    return save_all_formats(fig, "figure3_multiperiod_adjustment", {
        "coverage_series_and_reference": {"history": BLUE, "plan": LIGHT_ORANGE, "nominal": GUIDE},
        "slope_references": {"full_state": INK, "ZLA": "#777777"},
    })


def build_figure4_boundary_and_randomization():
    context = pd.read_csv(OUT_JULIA / "context_sensitivity_summary.csv")
    mrt = pd.read_csv(OUT_JULIA / "mrt_effect_summary.csv")
    fig, (bias_ax, coverage_ax) = plt.subplots(1, 2, figsize=(WIDTH, 3.96))
    fig.subplots_adjust(left=0.105, right=0.977, bottom=0.364, top=0.892, wspace=0.37)

    proxy = context.loc[context["context_strength"].eq(1) & context["proxy_r2"].notna()]
    proxy = proxy.sort_values("proxy_r2")
    bias_ax.axhline(0, color=GUIDE, ls=":", lw=0.9)
    bias_ax.plot(proxy["proxy_r2"], proxy["bias"], color=ORANGE, marker="s", ms=5.1, lw=1.45)
    panel_title(bias_ax, "(A) Unrecorded Context Bias")
    bias_ax.set(xlim=(-0.07, 1.07), ylim=(-0.06, 0.60),
                xlabel=r"Proxy squared correlation ($R^2$), $c = 1.00$",
                ylabel="Standardized action-slope bias")
    bias_ax.set_xticks([0, 0.25, 0.50, 0.75, 1], ["0", ".25", ".50", ".75", "1.00"])
    set_ticks(bias_ax.yaxis, [0, 0.1, 0.2, 0.3, 0.4, 0.5])

    no_proxy = context.loc[context["proxy_r2"].isna()].sort_values("context_strength")
    inset = bias_ax.inset_axes([0.51, 0.65, 0.46, 0.33])
    inset.set_facecolor("#FFFFFF")
    inset.spines["left"].set_visible(False)
    inset.set_title("No proxy", fontsize=8.5, pad=4)
    inset.plot(no_proxy["context_strength"], no_proxy["bias"], color=BLUE, ls="--",
               marker="o", mfc="white", ms=3.8, lw=1.05)
    for (x, value), (dx, dy), align in zip(
        zip(no_proxy["context_strength"], no_proxy["bias"]),
        [(-3, 9), (-4, 8), (0, 6)], ["left", "center", "right"],
    ):
        inset.annotate(f"{value:.3f}", (x, value), xytext=(dx, dy),
                       textcoords="offset points", ha=align, fontsize=7.7)
    inset.set(xlim=(-0.10, 1.10), ylim=(-0.07, 0.62))
    inset.set_yticks([])
    inset.set_xticks([0, 0.5, 1], ["0", "0.50", "1.00"])
    inset.tick_params(axis="x", labelsize=7.6, length=2, pad=2)
    inset.set_xlabel(r"Context strength ($c$)", fontsize=7.7, labelpad=2)

    coverage_ax.axhline(0.95, color=GUIDE, ls="--", lw=1.1)
    panel_title(coverage_ax, "(B) Sequential Randomization")
    styles = [
        ("spaced", "Spaced retrieval", BLUE, "o", BLUE, "-", -1.7),
        ("tutor", "Adaptive tutor", LIGHT_ORANGE, "^", "white", "-.", 1.7),
    ]
    footer_y = [0.169, 0.116]
    for (architecture, label, color, marker, face, linestyle, offset), ypos in zip(styles, footer_y):
        primary = mrt.loc[mrt["architecture"].eq(architecture)].sort_values("n_people")
        legacy = pd.read_csv(LEGACY_OUT / f"mrt_effect_replications_{architecture}_summary.csv")
        legacy = legacy.set_index("n_people").loc[primary["n_people"]]
        np.testing.assert_allclose(primary["coverage"], legacy["coverage_all"], atol=1e-12, rtol=0)
        coverage_ax.errorbar(
            primary["n_people"] + offset, primary["coverage"],
            yerr=1.96 * primary["coverage_mcse"],
            color=color, ls=linestyle, lw=1.45, marker=marker, ms=5.3, mfc=face,
            mec=INK, mew=0.7, capsize=2.5, elinewidth=1.1,
        )
        line = Line2D([0.582, 0.618], [ypos, ypos], transform=fig.transFigure, color=color,
                      ls=linestyle, lw=1.35, marker=marker, markevery=[0], ms=5.0,
                      mfc=face, mec=INK, mew=0.7)
        fig.add_artist(line)
        coverage = proportion(legacy.loc[12, "coverage_all"], 3)
        wrong_sign = proportion(legacy.loc[12, "wrong_sign"], 3)
        fig.text(0.628, ypos, f"{label}   {coverage} cov., {wrong_sign} sign error",
                 va="center", fontsize=8.45)

    coverage_ax.set(xlim=(5, 107), ylim=(0.922, 0.975),
                    xlabel=r"Learner clusters ($N$)", ylabel="95% CR2/Satterthwaite coverage")
    set_ticks(coverage_ax.xaxis, [12, 30, 60, 100])
    set_ticks(coverage_ax.yaxis, [0.93, 0.94, 0.95, 0.96, 0.97], bounded=True)
    coverage_ax.text(0.99, 0.97, "Nominal coverage (.95)", transform=coverage_ax.transAxes,
                     ha="right", va="top", fontsize=8.3)
    fig.text(0.574, 0.219, r"At $N = 12$", va="center", fontsize=8.7, weight="bold")
    note(fig, r"Panel B shows $\pm 1.96 \times$ MCSE bars. Series are offset horizontally.")
    return save_all_formats(fig, "figure4_boundary_and_randomization", {
        "context_series": {"proxy": ORANGE, "no_proxy": BLUE},
        "coverage_series_and_reference": {"spaced": BLUE, "tutor": LIGHT_ORANGE, "nominal": GUIDE},
    })


def main():
    results = [
        build_figure1_decision_audit(),
        build_figure2_analytic_prediction(),
        build_figure3_multiperiod_adjustment(),
        build_figure4_boundary_and_randomization(),
    ]
    print(json.dumps(results, indent=2))
    return results


if __name__ == "__main__":
    main()
