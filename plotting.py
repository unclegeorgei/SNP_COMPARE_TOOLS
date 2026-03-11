"""Plotting utilities for matrix element comparison."""

from __future__ import annotations

from pathlib import Path

import matplotlib

# Keep matplotlib non-interactive for better packaging/runtime stability.
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402


class PlotError(Exception):
    """Raised when plotting fails."""


EPS = 1e-20


def save_comparison_plot(
    output_png: str,
    frequency_hz: np.ndarray,
    value_a: np.ndarray,
    value_b: np.ndarray,
    label_a: str,
    label_b: str,
    element_label: str,
) -> str:
    """Save original curve comparison plot using log-log scale."""
    output_path = Path(output_png)

    try:
        f_plot = np.clip(frequency_hz, EPS, None)
        a_plot = np.clip(value_a, EPS, None)
        b_plot = np.clip(value_b, EPS, None)

        fig, ax = plt.subplots(figsize=(8, 5))
        ax.loglog(f_plot, a_plot, label=label_a, linewidth=1.8, linestyle="-")
        ax.loglog(f_plot, b_plot, label=label_b, linewidth=1.8, linestyle="--")

        ax.set_xlabel("Frequency (Hz)")
        ax.set_ylabel(f"abs({element_label})")
        ax.set_title(f"Comparison of {element_label}")
        ax.grid(True, which="both", linestyle="--", alpha=0.4)
        ax.legend()
        fig.tight_layout()
        fig.savefig(output_path, dpi=150)
        plt.close(fig)
    except Exception as exc:
        raise PlotError(f"绘图失败: {output_path.name} ({exc})") from exc

    return str(output_path)


def save_error_plot(
    output_png: str,
    frequency_hz: np.ndarray,
    error_percent: np.ndarray,
    element_label: str,
    label_a: str,
    label_b: str,
) -> str:
    """Save error-percent curve: x=freq, y=error%."""
    output_path = Path(output_png)

    try:
        f_plot = np.clip(frequency_hz, EPS, None)

        fig, ax = plt.subplots(figsize=(8, 5))
        ax.semilogx(f_plot, error_percent, linewidth=1.8)

        ax.set_xlabel("Frequency (Hz)")
        ax.set_ylabel("Error (%)")
        ax.set_title(f"Error of {element_label}: {label_a} vs {label_b}")
        ax.grid(True, which="both", linestyle="--", alpha=0.4)
        fig.tight_layout()
        fig.savefig(output_path, dpi=150)
        plt.close(fig)
    except Exception as exc:
        raise PlotError(f"误差曲线绘图失败: {output_path.name} ({exc})") from exc

    return str(output_path)
