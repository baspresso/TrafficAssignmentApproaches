"""Check paired solver measurements and draw the cold/warm timing figure."""

import argparse
from io import BytesIO
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import FuncFormatter, LogLocator, NullFormatter
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
DATA = HERE / "data" / "timings.csv"
NAMES = {"SiouxFalls": "Sioux Falls", "ChicagoSketch": "Chicago Sketch"}
PATTERNS = ("Single", "Pair", "Broad")
INK, TEAL, BLUE = "#183648", "#00766b", "#3d609d"
STYLE = {
    "font.size": 10, "text.color": INK, "axes.labelcolor": INK, "axes.titleweight": "bold",
    "axes.titlelocation": "left", "axes.titlesize": 11, "axes.titlepad": 10,
    "axes.spines.top": False, "axes.spines.right": False, "axes.edgecolor": "#becdd4",
    "xtick.color": INK, "ytick.color": INK, "grid.color": "#dbe5e9", "axes.axisbelow": True,
    "legend.frameon": False, "figure.dpi": 110, "pdf.fonttype": 42,
}


def load_timings(path=DATA):
    """Return one row per draw, taking ratios within each matched repeat first."""
    rows = pd.read_csv(path, float_precision="round_trip")
    keys = ["dataset", "case_index", "case", "regime", "draw"]
    errors = ["od_error", "flow_error", "balance", "cost_error"]
    valid = (rows.dataset.isin(NAMES) & rows.regime.isin(PATTERNS) & rows.start.isin(["cold", "warm"])
             & rows.valid.eq(True) & rows.status.eq("ok") & rows.target.eq(1e-12)
             & rows[["gap", "independent_gap"]].abs().le(1e-12).all(axis=1)
             & rows[errors].abs().lt(1e-7).all(axis=1) & rows.min_flow.ge(-1e-8)
             & rows.seconds.gt(0) & np.isfinite(rows.seconds) & rows.sweeps.between(0, 600)
             & rows.draw.ge(1) & rows.repeat.ge(1) & rows.position.isin([1, 2]))
    if rows.empty or not valid.all() or rows[keys].isna().any().any():
        raise ValueError(f"Missing or invalid assignment measurements in {path}")
    cases = rows[keys].drop_duplicates()
    if (cases.duplicated(["dataset", "case_index"]).any()
            or cases.duplicated(["dataset", "regime", "draw"]).any()):
        raise ValueError("Inconsistent case identifiers or duplicate draws")
    pairs = rows.pivot(index=[*keys, "repeat"], columns="start", values=["seconds", "sweeps", "position"])
    if (set(pairs.seconds) != {"cold", "warm"} or pairs.isna().any().any()
            or pairs.position.cold.eq(pairs.position.warm).any()
            or len(pairs) != len(cases) * rows.repeat.max()):
        raise ValueError("Expected one cold and one warm solve for every draw and repeat")
    if pairs.sweeps.groupby(level=keys).nunique().gt(1).any().any():
        raise ValueError("Repeated solves differ in sweep count")
    times = pairs.seconds.assign(speedup=pairs.seconds.cold / pairs.seconds.warm,
                                 warm_sweeps=pairs.sweeps.warm)
    return times.groupby(level=keys).median().reset_index()


def main_time(data):
    """One vertical connector per update. Networks have separate log scales."""
    networks = [name for name in NAMES if name in set(data.dataset)]
    patterns = [pattern for pattern in PATTERNS if pattern in set(data.regime)]
    fig, axes = plt.subplots(len(networks), len(patterns), layout="constrained", squeeze=False,
                             sharey="row", figsize=(max(7, 4.1 * len(patterns)), 3.05 * len(networks) + 1.3))
    for row, name in zip(axes, networks):
        network = data[data.dataset.eq(name)]
        factor = 1000 if name == "SiouxFalls" else 1
        bounds = network[["warm", "cold"]] * factor
        lo, hi = bounds.min().min() * .82, bounds.max().max() * 1.2
        for ax, pattern in zip(row, patterns):
            sample = network[network.regime.eq(pattern)].sort_values("draw")
            if sample.empty:
                ax.set_axis_off()
                continue
            ax.set_yscale("log")
            ax.set_ylim(lo, hi)
            subs = (1, 2, 5)
            if hi / lo < 4:
                subs = (1, 1.25, 1.5, 2, 2.5, 3, 4, 5, 6, 7, 8, 9)
            elif hi / lo < 12:
                subs = (1, 1.5, 2, 3, 5, 7)
            ax.yaxis.set_major_locator(LogLocator(subs=subs, numticks=10))
            ax.yaxis.set_major_formatter(FuncFormatter(lambda y, _: f"{y:g}"))
            ax.yaxis.set_minor_formatter(NullFormatter())
            ax.grid(axis="y")
            if ax is row[0]:
                ax.set_ylabel("Solver time (ms)" if factor == 1000 else "Solver time (s)")
            x = sample.draw
            ax.set_xticks(sorted({x.min(), x.max(), *x[x.mod(5).eq(0)]}))
            if ax.get_subplotspec().is_last_row():
                ax.set_xlabel("Draw within pattern")
            ax.set_xlim(x.min() - .75, x.max() + .75)
            warm, cold = sample.warm * factor, sample.cold * factor
            zero = sample.warm_sweeps.eq(0)
            ax.vlines(x, warm, cold, color="#9cafc6", lw=1.3)
            ax.scatter(x, cold, s=31, color=BLUE, zorder=3)
            ax.scatter(x[~zero], warm[~zero], s=42, color=TEAL, edgecolors="white", zorder=4)
            ax.scatter(x[zero], warm[zero], s=38, marker="D", facecolors="white",
                       edgecolors=np.repeat(TEAL, zero.sum()), lw=1.5, zorder=4)
            ax.set_title(f"{NAMES[name]}   ·   {pattern}")
    fig.suptitle("Cold and warm solve times   ·   early checks   ·   relative gap target 10⁻¹²",
                 fontsize=15, weight="bold")
    handles = [Line2D([], [], ls="", marker="o", color=BLUE, label="Cold"),
               Line2D([], [], ls="", marker="o", color=TEAL, label="Warm")]
    if data.warm_sweeps.eq(0).any():
        handles.append(Line2D([], [], ls="", marker="D", color=TEAL, mfc="white", label="Zero warm sweeps"))
    fig.legend(handles=handles, loc="outside lower center", ncols=min(len(handles), len(patterns) + 1))
    return fig


def show(path=DATA):
    """Display a freshly rendered chart without changing the saved files."""
    from IPython.display import Image, display

    with plt.rc_context(STYLE):
        fig = main_time(load_timings(path))
        png = BytesIO()
        fig.savefig(png, format="png", dpi=180, bbox_inches="tight")
        plt.close(fig)
        display(Image(data=png.getvalue(), width=1100))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("timings", nargs="?", type=Path, default=DATA)
    parser.add_argument("--output", type=Path, default=HERE / "figures")
    args = parser.parse_args()
    with plt.rc_context(STYLE):
        figure = main_time(load_timings(args.timings))
        args.output.mkdir(exist_ok=True, parents=True)
        for ext in ("pdf", "png"):
            figure.savefig(args.output / f"main_time.{ext}", dpi=180, bbox_inches="tight")
        plt.close(figure)
