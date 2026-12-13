"""Shared plotting helpers so every figure uses the same colour per group."""

from __future__ import annotations

from matplotlib import colormaps


def group_colors(groups) -> dict:
    """Map each group name to a fixed colour (alphabetical order, tab10 palette)."""
    palette = colormaps["tab10"].colors
    return {g: palette[i % len(palette)] for i, g in enumerate(sorted(set(groups)))}
