"""Error calculation and CSV export."""

from __future__ import annotations

import csv
from pathlib import Path

import numpy as np


class ErrorCalculationError(Exception):
    """Raised when error calculation/export fails."""


def compute_error_percent(value_a: np.ndarray, value_b: np.ndarray) -> np.ndarray:
    """Compute pointwise percent error using value_a as reference.

    error_percent = abs(value_b - value_a) / abs(value_a) * 100
    If reference is 0, returns NaN for that point.
    """
    value_a_abs = np.abs(value_a)
    diff = np.abs(value_b - value_a)
    error = np.full_like(value_a_abs, np.nan, dtype=float)
    valid = value_a_abs > 0
    error[valid] = diff[valid] / value_a_abs[valid] * 100.0
    return error


def write_csv(
    output_csv: str,
    frequency_hz: np.ndarray,
    value_a: np.ndarray,
    value_b: np.ndarray,
    error_percent: np.ndarray,
) -> str:
    """Write comparison data to CSV."""
    output_path = Path(output_csv)
    try:
        with output_path.open("w", newline="", encoding="utf-8") as f:
            writer = csv.writer(f)
            writer.writerow(["frequency_hz", "value_a", "value_b", "error_percent"])
            for row in zip(frequency_hz, value_a, value_b, error_percent):
                writer.writerow(row)
    except Exception as exc:
        raise ErrorCalculationError(f"CSV 写入失败: {output_path.name} ({exc})") from exc

    return str(output_path)
