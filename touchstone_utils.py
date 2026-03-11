"""Touchstone file loading and matrix element extraction."""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import numpy as np
import skrf as rf


class TouchstoneError(Exception):
    """Base error for touchstone related failures."""


class ParseError(TouchstoneError):
    """Raised when touchstone parsing fails."""


class ParameterIndexError(TouchstoneError):
    """Raised when matrix element index is out of range."""


@dataclass
class ParameterSeries:
    """Frequency and linear magnitude series for one matrix element."""

    frequency_hz: np.ndarray
    value: np.ndarray
    nports: int


def load_network(file_path: str) -> rf.Network:
    """Load a touchstone file into scikit-rf network."""
    try:
        return rf.Network(file_path)
    except Exception as exc:
        raise ParseError(f"文件解析失败: {Path(file_path).name} ({exc})") from exc


def extract_parameter_series(
    network: rf.Network,
    i: int,
    j: int,
    matrix_type: str,
) -> ParameterSeries:
    """Extract abs(Mij) series from S or Z matrix."""
    if i < 0 or j < 0 or i >= network.nports or j >= network.nports:
        raise ParameterIndexError(
            f"参数索引越界: 请求 {matrix_type.upper()}{i + 1}{j + 1}, 但文件端口数为 {network.nports}"
        )

    matrix_type = matrix_type.upper()
    if matrix_type == "S":
        matrix = network.s
    elif matrix_type == "Z":
        matrix = network.z
    else:
        raise ParameterIndexError(f"不支持的参数类型: {matrix_type}")

    frequency_hz = np.asarray(network.f, dtype=float)
    values = np.abs(np.asarray(matrix[:, i, j], dtype=complex))

    return ParameterSeries(
        frequency_hz=frequency_hz,
        value=values,
        nports=network.nports,
    )
