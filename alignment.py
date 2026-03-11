"""Frequency alignment and interpolation utilities."""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np


class AlignmentError(Exception):
    """Raised when alignment/interpolation cannot proceed."""


@dataclass
class AlignedSeries:
    frequency_hz: np.ndarray
    value_a: np.ndarray
    value_b: np.ndarray


def align_and_interpolate(
    frequency_a: np.ndarray,
    value_a: np.ndarray,
    frequency_b: np.ndarray,
    value_b: np.ndarray,
) -> AlignedSeries:
    """Align curves to the first curve frequency points inside common band.

    The returned frequency is a subset of frequency_a in the overlap region,
    and value_b is interpolated to those points.
    """
    if frequency_a.size == 0 or frequency_b.size == 0:
        raise AlignmentError("频率数据为空，无法对齐")

    low = max(float(np.min(frequency_a)), float(np.min(frequency_b)))
    high = min(float(np.max(frequency_a)), float(np.max(frequency_b)))

    if low > high:
        raise AlignmentError("没有公共频段，无法比较")

    mask_a = (frequency_a >= low) & (frequency_a <= high)
    freq_common = frequency_a[mask_a]
    val_a_common = value_a[mask_a]

    if freq_common.size == 0:
        raise AlignmentError("公共频段内没有可用频点")

    sort_idx_b = np.argsort(frequency_b)
    freq_b_sorted = frequency_b[sort_idx_b]
    val_b_sorted = value_b[sort_idx_b]

    if np.unique(freq_b_sorted).size < 2:
        raise AlignmentError("第二个文件频率点不足，无法插值")

    # np.interp requires ascending x.
    val_b_interp = np.interp(freq_common, freq_b_sorted, val_b_sorted)

    return AlignedSeries(
        frequency_hz=freq_common,
        value_a=val_a_common,
        value_b=val_b_interp,
    )
