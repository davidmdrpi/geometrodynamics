"""Half-perimeter widths on canonical phase planes. See docs/phase_width.md."""

from __future__ import annotations

import numpy as np
from scipy.special import ellipe


def phase_blocks(matrix: np.ndarray) -> np.ndarray:
    """Real map in (all q, all p) order -> blocks indexed by output, input, q/p, q/p."""
    s = np.asarray(matrix)
    if (s.ndim != 2 or s.shape[0] != s.shape[1] or not s.size or s.shape[0] % 2
            or np.iscomplexobj(s) or not np.isfinite(s).all()):
        raise ValueError("expected a finite real square map of positive even dimension")
    n = len(s) // 2
    return s.astype(float, copy=False).reshape(2, n, 2, n).transpose(1, 3, 0, 2)


def widths(blocks: np.ndarray) -> np.ndarray:
    """Ellipse perimeter / (2π), including the doubled segment and point limits."""
    major, minor = np.moveaxis(np.linalg.svd(blocks, compute_uv=False), -1, 0)
    ratio = np.divide(minor, major, out=np.zeros_like(major), where=major > 0)
    return 2 * major * ellipe(1 - ratio ** 2) / np.pi


def projected_widths(blocks: np.ndarray, directions: int) -> np.ndarray:
    """Mean projected radius, computed directly from the real map without an SVD."""
    if directions < 1:
        raise ValueError("directions must be positive")
    total = np.zeros(blocks.shape[:-2])
    for angle in np.arange(directions) * (np.pi / directions):
        row = np.cos(angle) * blocks[..., 0, :] + np.sin(angle) * blocks[..., 1, :]
        total += np.hypot(row[..., 0], row[..., 1])
    return total / directions


def measure(matrix: np.ndarray, *, directions: int = 0) -> dict:
    """Measure the blockwise excess, conjugate mixing and largest bound violation.

    The local formula works for any real map. Identifying the determinant sum
    with the number of pairs additionally requires symplecticity.
    """
    blocks = phase_blocks(matrix)
    a, b = blocks[..., 0, 0], blocks[..., 0, 1]
    c, d = blocks[..., 1, 0], blocks[..., 1, 1]
    signed = a * d - b * c
    beta2 = ((a - d) ** 2 + (b + c) ** 2) / 4
    excess = widths(blocks) ** 2 - signed
    result = {
        "pairs": len(blocks),
        "X": float(excess.sum()),
        "B": float(beta2.sum()),
        "max_bound_violation": float(max(0, (1.5 * beta2 - excess).max(),
                                         (excess - 2 * beta2).max())),
        "max_column_defect": float(np.max(np.abs(signed.sum(axis=0) - 1))),
    }
    if directions:
        result["projected_X"] = float((projected_widths(blocks, directions) ** 2 - signed).sum())
    return result
