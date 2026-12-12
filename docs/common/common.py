# WARNING: THIS FILE CONTAINS HEAVY AI USAGE, IT IS THE ONLY SUCH FILE!!!
# AI WAS USED HERE SINCE A LOT OF HTE PLOTTING CODE IS REPETITIVE AND BORING.


from pathlib import Path
import os

import matplotlib.pyplot as plt
import numpy as np
import imageio

from numba import types  # type: ignore


# ============================================================
# Numba signatures
# ============================================================

energySignature = types.float64(
    types.float64,  # x
    types.float64,  # y
    types.float64,  # S
    types.float64,  # Sx
    types.float64,  # Sy
    types.float64,  # Sxx
    types.float64,  # Sxy
    types.float64,  # Syx
    types.float64,  # Syy
)

scheduleSignature = types.float64(
    types.int32,  # currIter
    types.int32,  # totalIter
)


# ============================================================
# Configuration
# ============================================================

CONFIG = {
    "figsize": (8, 5),
    "dpi": 300,
    "grid_alpha": 0.3,

    "beta_color": "tab:orange",
    "beta_alpha": 0.12,
    "beta_linewidth": 1.5,

    "data_linewidth": 1.5,

    "save": True,
    "show": False,

    "rasterize": True,

    "move_labels": (
        "MOVE_MU",
        "MOVE_COEFFICIENT",
        "MOVE_SIGMA",
    ),
}


# ============================================================
# PPM conversion
# ============================================================

def convert_ppm_to_png(filepath):
    output_file = os.path.splitext(filepath)[0] + ".png"

    imageio.imwrite(output_file, imageio.imread(filepath))
    os.remove(filepath)

    return output_file


# ============================================================
# Data extraction
# ============================================================

def _values(metrics, attribute):
    return np.asarray([
        getattr(metric, attribute)
        for metric in metrics
    ])


def _iterations(metrics):
    return _values(metrics, "iteration")


def _beta(metrics):
    return _values(metrics, "beta")


# ============================================================
# Plot setup
# ============================================================

def _setup_plot(title, ylabel, metrics):
    fig, ax = plt.subplots(figsize=CONFIG["figsize"])

    iterations = _iterations(metrics)
    beta = _beta(metrics)

    ax.set_title(title)
    ax.set_xlabel("Iteration")
    ax.set_ylabel(ylabel)

    ax.grid(True, alpha=CONFIG["grid_alpha"])
    ax.set_axisbelow(True)

    beta_ax = ax.twinx()

    beta_ax.fill_between(
        iterations,
        beta,
        alpha=CONFIG["beta_alpha"],
        color=CONFIG["beta_color"],
        zorder=0,
        rasterized=CONFIG["rasterize"],
    )

    beta_line, = beta_ax.plot(
        iterations,
        beta,
        color=CONFIG["beta_color"],
        linewidth=CONFIG["beta_linewidth"],
        alpha=0.5,
        label="Beta",
        zorder=0,
    )

    if CONFIG["rasterize"]:
        beta_line.set_rasterized(True)

    beta_ax.set_ylabel(
        "Beta",
        color=CONFIG["beta_color"],
    )

    beta_ax.tick_params(
        axis="y",
        labelcolor=CONFIG["beta_color"],
    )

    return fig, ax


def _plot_line(ax, iterations, values, label):
    line, = ax.plot(
        iterations,
        values,
        linewidth=CONFIG["data_linewidth"],
        label=label,
        zorder=3,
    )

    if CONFIG["rasterize"]:
        line.set_rasterized(True)

    return line


def _finish_plot(fig, filename, output_dir):
    fig.tight_layout()

    if CONFIG["save"]:
        output_dir.mkdir(parents=True, exist_ok=True)

        fig.savefig(
            output_dir / f"{filename}.pdf",
            format="pdf",
            dpi=CONFIG["dpi"],
            bbox_inches="tight",
        )

    if CONFIG["show"]:
        plt.show()

    plt.close(fig)


# ============================================================
# Integral error
# ============================================================

def plot_integral_error(metrics, output_dir, seed):
    iterations = _iterations(metrics)

    incremental = _values(metrics, "incrementalIntegral")
    real = _values(metrics, "fullIntegral")

    error = np.abs(incremental - real)

    fig, ax = _setup_plot(
        "Integral Error",
        "|Incremental Integral - Real Integral|",
        metrics,
    )

    _plot_line(
        ax,
        iterations,
        error,
        "Absolute integral error",
    )

    ax.set_yscale("log")
    ax.legend(loc="upper left")

    _finish_plot(
        fig,
        f"seed_{seed}_integral_error",
        output_dir,
    )


# ============================================================
# Energy
# ============================================================

def plot_energy(metrics, output_dir, seed, target=None):
    iterations = _iterations(metrics)
    energy = _values(metrics, "energyValue")

    if target is not None:
        values = np.abs(energy - target)

        title = "Energy Error"
        ylabel = "|Energy - Target|"
        filename = "energy_error"
        label = "Absolute energy error"

    else:
        values = energy

        title = "Energy"
        ylabel = "Energy"
        filename = "energy"
        label = "Energy"

    fig, ax = _setup_plot(
        title,
        ylabel,
        metrics,
    )

    _plot_line(
        ax,
        iterations,
        values,
        label,
    )

    if target is not None:
        ax.set_yscale("log")

    ax.legend(loc="upper left")

    _finish_plot(
        fig,
        f"seed_{seed}_{filename}",
        output_dir,
    )


# ============================================================
# Acceptance / rejection
# ============================================================

def plot_acceptance(metrics, output_dir, seed):
    iterations = _iterations(metrics)

    for index, move_label in enumerate(CONFIG["move_labels"]):

        accepted = np.asarray([
            metric.accepted[index]
            for metric in metrics
        ])

        rejected = np.asarray([
            metric.rejected[index]
            for metric in metrics
        ])

        fig, ax = _setup_plot(
            f"Acceptance / Rejection - {move_label}",
            "Number of Moves",
            metrics,
        )

        _plot_line(
            ax,
            iterations,
            accepted,
            "Accepted",
        )

        _plot_line(
            ax,
            iterations,
            rejected,
            "Rejected",
        )

        ax.legend(loc="upper left")

        _finish_plot(
            fig,
            f"seed_{seed}_acceptance_{move_label.lower()}",
            output_dir,
        )


# ============================================================
# Constraints
# ============================================================

def plot_constraints(metrics, output_dir, seed):
    iterations = _iterations(metrics)

    constraint_count = max(
        (len(metric.constraintValue) for metric in metrics),
        default=0,
    )

    for index in range(constraint_count):

        values = np.asarray([
            metric.constraintValue[index]
            if index < len(metric.constraintValue)
            else np.nan
            for metric in metrics
        ])

        fig, ax = _setup_plot(
            f"Constraint {index}",
            f"|Constraint {index}|",
            metrics,
        )

        _plot_line(
            ax,
            iterations,
            np.abs(values),
            f"|Constraint {index}|",
        )

        ax.set_yscale("log")
        ax.legend(loc="upper left")

        _finish_plot(
            fig,
            f"seed_{seed}_constraint_{index}",
            output_dir,
        )


# ============================================================
# Boundary condition
# ============================================================

def plot_boundary_condition(metrics, output_dir, seed):
    iterations = _iterations(metrics)

    values = np.abs(
        _values(metrics, "boundaryConditionValue")
    )

    fig, ax = _setup_plot(
        "Boundary Condition Error",
        "|Boundary Condition Value|",
        metrics,
    )

    _plot_line(
        ax,
        iterations,
        values,
        "Absolute boundary condition value",
    )

    ax.set_yscale("log")
    ax.legend(loc="upper left")

    _finish_plot(
        fig,
        f"seed_{seed}_boundary_condition",
        output_dir,
    )


# ============================================================
# Public API
# ============================================================

def plot_metrics(metrics, output_dir, seed, target=None):
    """
    Generate annealing metric plots as rasterized PDFs.

    Parameters
    ----------
    metrics:
        Sequence of annealingMetricsUnit objects.

    output_dir:
        Directory where plots will be saved.

    seed:
        Simulation seed, included in every output filename.

    target:
        Optional target energy. If provided, plot absolute
        energy error instead of raw energy.
    """

    if len(metrics) == 0:
        raise ValueError("No annealing metrics provided.")

    output_dir = Path(output_dir)

    metrics = sorted(
        metrics,
        key=lambda metric: metric.iteration,
    )

    plot_integral_error(metrics, output_dir, seed)

    plot_energy(
        metrics,
        output_dir,
        seed,
        target=target,
    )

    plot_acceptance(metrics, output_dir, seed)

    plot_constraints(metrics, output_dir, seed)

    plot_boundary_condition(metrics, output_dir, seed)

