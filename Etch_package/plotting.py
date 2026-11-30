"""Plots of two-dimensional level-set fields in physical coordinates."""

import numpy as np


def _figure(field, spacing, unit, elapsed_time, reference):
    from matplotlib.figure import Figure

    dy, dx = np.broadcast_to(spacing, (2,))
    rows, columns = field.shape
    x = np.arange(columns) * dx
    depth = np.arange(rows) * dy
    figure = Figure(layout="constrained")
    axes = figure.subplots()
    axes.contourf(x, depth, field <= 0, levels=[-0.5, 0.5, 1.5], colors=["#f0f4f8", "#aac3d5"])
    if field.min() < 0 < field.max():
        axes.contour(x, depth, field, levels=[0.0], colors=["#183449"])
    if reference is not None:
        axes.plot(*reference.T, color="#ac4e21", linestyle="--", label="Reference profile")
        axes.legend(loc="best")
    axes.set(
        xlabel=f"x ({unit})",
        ylabel=f"Depth ({unit})",
        title=f"Interface at {elapsed_time:g} s",
        aspect="equal",
        xlim=(x[0], x[-1]),
        ylim=(depth[-1], depth[0]),
    )
    return figure


def save_profile(field, spacing, path, *, unit, elapsed_time, reference=None):
    """Write a plot of the material, interface and optional reference curve."""
    _figure(field, spacing, unit, elapsed_time, reference).savefig(path, dpi=160)


def save_animation(snapshots, spacing, path, *, unit):
    """Render collected snapshots and write a single GIF."""
    from io import BytesIO

    from PIL import Image

    frames = []
    for elapsed_time, field in snapshots:
        figure = _figure(field, spacing, unit, elapsed_time, reference=None)
        with BytesIO() as buffer:
            figure.savefig(buffer, format="png", dpi=100)
            buffer.seek(0)
            with Image.open(buffer) as frame:
                frames.append(frame.convert("P", palette=Image.Palette.ADAPTIVE))
    frames[0].save(path, save_all=True, append_images=frames[1:], duration=200, loop=0)
