"""Initial level sets for the two thesis profiles, sampled on (depth, x) grids."""

from operator import index
from pathlib import Path

import numpy as np


DATA_DIRECTORY = Path(__file__).resolve().with_name("data")
ETCH_SPACING = 0.25  # nm
EPITAXY_SPACING = 1.0 / 6.0  # µm
ETCH_DOMAIN = (50.0, 50.0)
EPITAXY_DOMAIN = (18.0, 10.0)


def _polyline(points):
    points = np.asarray(points, dtype=float)
    if points.ndim != 2 or points.shape[1] != 2 or not np.isfinite(points).all():
        raise ValueError("Profile coordinates must be a finite array of (x, y) pairs")
    if len(points) < 2:
        raise ValueError("A profile must contain at least two distinct points")
    points = points[np.r_[True, np.any(np.diff(points, axis=0) != 0, axis=1)]]
    if len(points) < 2:
        raise ValueError("A profile must contain at least two distinct points")
    return points


def read_profile_csv(path):
    """Read an ordered, two-column coordinate file without a header."""
    with Path(path).open(encoding="utf-8-sig") as stream:
        rows = np.loadtxt(stream, delimiter=",", ndmin=2)
    return _polyline(rows)


def _grid_parameters(shape, spacing, domain=None):
    spacing = float(spacing)
    if not np.isfinite(spacing) or spacing <= 0:
        raise ValueError("Grid spacing must be finite and positive")
    if shape is None and domain is not None:
        shape = tuple(max(2, int(np.ceil(length / spacing))) for length in domain)
    if shape is None or len(shape) != 2:
        raise ValueError("Grid shape must be (rows, columns) with at least two samples per axis")
    shape = tuple(index(length) for length in shape)
    if any(length < 2 for length in shape):
        raise ValueError("Grid shape must be (rows, columns) with at least two samples per axis")
    return shape, spacing


def signed_distance_profile(points, shape, spacing, *, closure=None):
    """Sample distance to an ordered (x, depth) polyline, negative in the solid.

    With no closure, the profile is a closed polygon and all edges contribute
    to the distance. For an open interface, supply the vertices of a closing
    path from its last point back to its first point to define the solid. The
    closing edges determine the interior and do not contribute to the distance.
    """
    points = _polyline(points)
    (rows, columns), spacing = _grid_parameters(shape, spacing)
    x = np.arange(columns)[None, :] * spacing
    depth = np.arange(rows)[:, None] * spacing
    if closure is None:
        if len(np.unique(points, axis=0)) < 3:
            raise ValueError("A closed profile requires at least three distinct vertices")
        polygon = np.vstack((points, points[0]))
        interface = polygon
    else:
        polygon = np.vstack((points, closure, points[0]))
        if not np.isfinite(polygon).all():
            raise ValueError("Closure vertices must be finite")
        interface = points

    # Each projection is exact for a segment, including vertical walls and corners.
    distance_squared = np.full((rows, columns), np.inf)
    for (x0, y0), (x1, y1) in zip(interface[:-1], interface[1:]):
        dx, dy = x1 - x0, y1 - y0
        length_squared = dx * dx + dy * dy
        if length_squared == 0:
            continue
        from_x, from_y = x - x0, depth - y0
        along = np.clip((from_x * dx + from_y * dy) / length_squared, 0.0, 1.0)
        distance = (from_x - along * dx) ** 2 + (from_y - along * dy) ** 2
        np.minimum(distance_squared, distance, out=distance_squared)

    # Half-open ray crossings count a shared vertex once and handle overhangs.
    solid = np.zeros((rows, columns), dtype=bool)
    for (x0, y0), (x1, y1) in zip(polygon[:-1], polygon[1:]):
        if y0 == y1:
            continue
        crosses = (depth >= min(y0, y1)) & (depth < max(y0, y1))
        crossing_x = x0 + (x1 - x0) * (depth - y0) / (y1 - y0)
        solid ^= crosses & (x < crossing_x)

    distance = np.sqrt(distance_squared)
    distance[solid] *= -1.0
    return distance


def etch_initial_profile(geometry_path=None, spacing=ETCH_SPACING, shape=None):
    """Sample the Qin recess in nm, with the solid to the left and below it."""
    shape, spacing = _grid_parameters(shape, spacing, ETCH_DOMAIN)
    source = DATA_DIRECTORY / "etch.csv" if geometry_path is None else geometry_path
    points = read_profile_csv(source)
    points[:, 1] *= -1
    if points[0, 1] > points[-1, 1]:
        points = points[::-1]

    # Continue the tabulated surface just past the top and right grid edges.
    top = min(0.0, points[0, 1]) - spacing
    right = max((shape[1] - 1) * spacing, points[-1, 0]) + spacing
    left = min(0.0, points[:, 0].min()) - spacing
    bottom = max((shape[0] - 1) * spacing, points[:, 1].max()) + spacing
    dx, dy = points[1] - points[0]
    top_x = points[0, 0] + (top - points[0, 1]) * (dx / dy if dy > 0 else 0.0)
    dx, dy = points[-1] - points[-2]
    right_y = points[-1, 1] + (right - points[-1, 0]) * (dy / dx if dx > 0 else 0.0)
    interface = np.vstack(((top_x, top), points, (right, right_y)))
    bottom = max(bottom, right_y + spacing)
    closure = ((right, bottom), (left, bottom), (left, top))
    return signed_distance_profile(interface, shape, spacing, closure=closure)


def epitaxy_initial_profile(geometry_path=None, spacing=EPITAXY_SPACING, shape=None):
    """Sample the SiC pillar in µm, converting the CSV elevation to grid depth."""
    shape, spacing = _grid_parameters(shape, spacing, EPITAXY_DOMAIN)
    source = DATA_DIRECTORY / "epitaxy.csv" if geometry_path is None else geometry_path
    points = read_profile_csv(source)
    points[:, 1] = EPITAXY_DOMAIN[0] - points[:, 1]
    if points[0, 0] > points[-1, 0]:
        points = points[::-1]

    # The end segments are the flat substrate outside the digitized pillar.
    left = min(0.0, points[:, 0].min()) - spacing
    right = max((shape[1] - 1) * spacing, points[:, 0].max()) + spacing
    bottom = max((shape[0] - 1) * spacing, points[:, 1].max()) + spacing
    interface = np.vstack(((left, points[0, 1]), points, (right, points[-1, 1])))
    closure = ((right, bottom), (left, bottom))
    return signed_distance_profile(interface, shape, spacing, closure=closure)
