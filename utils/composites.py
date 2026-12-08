"""Percentile-stretched RGB composites."""

from __future__ import annotations

import numpy as np


class CompositeRenderer:
    """Render float32 band stacks as display RGB without clipping data."""

    def __init__(self, percentiles: tuple[float, float] = (2.0, 98.0)) -> None:
        self.percentiles = percentiles

    def stretch(
        self,
        stack: np.ndarray,
        indices: tuple[int, int, int] | list[int],
    ) -> np.ndarray:
        """Return a float32 RGB composite stretched by per-channel percentiles."""
        rgb = np.transpose(stack[indices], (1, 2, 0))
        low, high = np.nanpercentile(rgb, self.percentiles, axis=(0, 1))
        return np.clip((rgb - low) / np.maximum(high - low, 1e-6), 0, 1).astype(np.float32)

    @staticmethod
    def as_uint8(rgb: np.ndarray) -> np.ndarray:
        """Convert a 0-1 float RGB array to uint8 for low-RAM display."""
        return (np.clip(rgb, 0, 1) * 255).round().astype(np.uint8)
