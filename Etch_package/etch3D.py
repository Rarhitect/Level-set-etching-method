"""Initialize and plot the legacy 3D extrusion of the Qin cross-section."""

import argparse
from operator import index
from pathlib import Path

import numpy as np

if __package__:
    from .error_calculations import zero_contours
    from .etch_geometry import DATA_DIRECTORY, etch_initial_profile
else:
    from error_calculations import zero_contours
    from etch_geometry import DATA_DIRECTORY, etch_initial_profile


def extruded_etch_profile(geometry_path=None, spacing=1.0, shape=None):
    """Return a signed distance volume with axes (depth, x, extrusion), in nm."""
    if shape is not None:
        if len(shape) != 3 or index(shape[2]) < 2:
            raise ValueError("Volume shape must be (depth, x, extrusion) with at least two samples per axis")
        section_shape = shape[:2]
    else:
        section_shape = None
    source = DATA_DIRECTORY / "initial Qin.csv" if geometry_path is None else geometry_path
    section = etch_initial_profile(source, spacing, section_shape)
    extrusion = section.shape[1] if shape is None else index(shape[2])
    # The interface is translationally invariant. Its nearest point has the
    # same extrusion coordinate, so every section has the same signed distance.
    return np.repeat(section[:, :, None], extrusion, axis=2)


def plot_extruded_profile(profile, spacing, output):
    """Save the zero contour of an extruded level set as a 3D surface."""
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure

    rows, columns, slices = profile.shape
    width = (columns - 1) * spacing
    depth = (rows - 1) * spacing
    end = (slices - 1) * spacing
    section = profile[:, :, 0]
    if not section.min() < 0 < section.max():
        raise ValueError("The selected grid does not span both sides of the interface")

    fig = Figure(figsize=(7, 5.5))
    FigureCanvasAgg(fig)
    ax = fig.add_subplot(projection="3d")
    for path in zero_contours(section, spacing):
        if len(path) < 2:
            continue
        horizontal = np.broadcast_to(path[:, 0], (2, len(path)))
        vertical = np.broadcast_to(path[:, 1], (2, len(path)))
        extrusion = np.broadcast_to([[0.0], [end]], (2, len(path)))
        ax.plot_surface(horizontal, extrusion, vertical, color="tab:blue",
                        rstride=1, cstride=1, antialiased=False)
    ax.set(xlabel="x (nm)", ylabel="Extrusion (nm)", zlabel="Depth (nm)",
           xlim=(0, width), ylim=(0, end), zlim=(depth, 0))
    ax.set_box_aspect((width, end, depth))
    fig.subplots_adjust(left=0.02, right=0.85, bottom=0.03, top=0.99)
    fig.savefig(output, dpi=150)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--geometry", type=Path, help="Cross-section CSV containing x and negative depth in nm")
    parser.add_argument("--spacing", type=float, default=1.0, help="Grid spacing in nm (default 1)")
    parser.add_argument("--shape", type=int, nargs=3, metavar=("DEPTH", "X", "EXTRUSION"))
    parser.add_argument("--output", type=Path, default=Path("initial_silicon.png"), help="Destination plot path")
    args = parser.parse_args(argv)
    profile = extruded_etch_profile(args.geometry, args.spacing, args.shape)
    plot_extruded_profile(profile, args.spacing, args.output)


if __name__ == "__main__":
    main()
