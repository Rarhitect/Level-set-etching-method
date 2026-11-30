"""Extract and compare 2D level-set boundaries in physical coordinates."""

from dataclasses import dataclass
from math import isfinite

from contourpy import contour_generator
import numpy as np


@dataclass(frozen=True)
class ContourError:
    """Bidirectional distances in the same length units as the input.

    Mean, RMS and p95 weight the two directions equally. Hausdorff is the
    largest distance at the sampled points, including clipped endpoints.
    """

    mean: float
    rms: float
    p95: float
    hausdorff: float


def zero_contours(field, spacing, *, origin=(0.0, 0.0)):
    """Return zero-level polylines as (x, y) arrays with y increasing by row.

    Use scalar spacing or (dy, dx). The origin is the (x, y) coordinate of
    field[0, 0]. Separate curves retain their order and connectivity.
    """
    field = np.asarray(field, dtype=float)
    if field.ndim != 2 or min(field.shape) < 2 or not np.isfinite(field).all():
        raise ValueError("field must be a finite 2D array with at least two nodes per axis")
    dy, dx = np.broadcast_to(np.asarray(spacing, dtype=float), (2,))
    if not (isfinite(dx) and isfinite(dy) and dx > 0 and dy > 0):
        raise ValueError("spacing must be positive and finite")
    x0, y0 = origin
    if not (isfinite(x0) and isfinite(y0)):
        raise ValueError("origin must be finite")
    x = x0 + dx * np.arange(field.shape[1])
    y = y0 + dy * np.arange(field.shape[0])
    return contour_generator(x=x, y=y, z=field).lines(0.0)


def _segments(curves):
    segments = []
    for curve in curves:
        curve = np.asarray(curve, dtype=float)
        if curve.ndim != 2 or curve.shape[1] != 2 or not np.isfinite(curve).all():
            raise ValueError("each contour must be a finite array of (x, y) points")
        segments.append(np.stack((curve[:-1], curve[1:]), axis=1))
    if not segments:
        return np.empty((0, 2, 2))
    return np.concatenate(segments)


def _clip(segments, bounds):
    starts, ends = segments.transpose(1, 0, 2)
    vectors = ends - starts
    low = np.zeros(len(segments))
    high = np.ones(len(segments))
    for axis in range(2):
        for side, sign in enumerate((1, -1)):
            bound = bounds[2 * axis + side]
            if bound is None:
                continue
            if not isfinite(bound):
                raise ValueError("bounds must be finite or None")
            slope = sign * vectors[:, axis]
            offset = sign * (bound - starts[:, axis])
            crossing = np.divide(offset, slope, out=np.zeros_like(slope), where=slope != 0)
            low = np.maximum(low, np.where(slope > 0, crossing, -np.inf))
            high = np.minimum(high, np.where(slope < 0, crossing, np.inf))
            high[(slope == 0) & (offset > 0)] = -np.inf
    valid = low < high
    return np.stack(
        (
            starts[valid] + vectors[valid] * low[valid, None],
            starts[valid] + vectors[valid] * high[valid, None],
        ),
        axis=1,
    )


def _sample(segments, sample_step):
    starts, ends = segments.transpose(1, 0, 2)
    lengths = np.linalg.norm(ends - starts, axis=1)
    counts = np.ceil(lengths / sample_step).astype(int)
    indices = np.repeat(np.arange(len(segments)), counts)
    offsets = np.repeat(np.cumsum(counts) - counts, counts)
    fractions = (np.arange(len(indices)) - offsets + 0.5) / counts[indices]
    points = starts[indices] + fractions[:, None] * (ends[indices] - starts[indices])
    return points, lengths[indices] / counts[indices]


def _distances(points, segments):
    starts, ends = segments.transpose(1, 0, 2)
    vectors = ends - starts
    lengths_squared = np.einsum("ij,ij->i", vectors, vectors)
    distances = np.empty(len(points))
    batch = max(1, 65_536 // len(segments))
    for first in range(0, len(points), batch):
        part = slice(first, first + batch)
        offsets = points[part, None, :] - starts
        fractions = np.einsum("ijk,jk->ij", offsets, vectors) / lengths_squared
        np.clip(fractions, 0.0, 1.0, out=fractions)
        offsets -= fractions[:, :, None] * vectors
        distances[part] = np.sqrt(np.einsum("ijk,ijk->ij", offsets, offsets).min(axis=1))
    return distances


def compare_contours(predicted, reference, *, sample_step, bounds=None):
    """Compare predicted polylines to one observed polyline.

    Distances are measured to line segments in both directions. Integrate
    with midpoint samples spaced at most sample_step apart. Restrict both
    sets of segments to (xmin, xmax, ymin, ymax) when bounds are given.
    Use None for an unbounded side of the comparison region.
    """
    if not isfinite(sample_step) or sample_step <= 0:
        raise ValueError("sample_step must be positive and finite")
    if bounds is not None and len(bounds) != 4:
        raise ValueError("bounds must contain xmin, xmax, ymin and ymax")
    predicted_segments = _segments(predicted)
    reference_segments = _segments((reference,))
    if bounds is not None:
        predicted_segments = _clip(predicted_segments, bounds)
        reference_segments = _clip(reference_segments, bounds)
    predicted_segments = predicted_segments[np.any(predicted_segments[:, 0] != predicted_segments[:, 1], axis=1)]
    reference_segments = reference_segments[np.any(reference_segments[:, 0] != reference_segments[:, 1], axis=1)]
    if not (len(predicted_segments) and len(reference_segments)):
        raise ValueError("comparison needs a predicted and reference contour within the bounds")

    distances = []
    weights = []
    hausdorff = 0.0
    for source, target in ((predicted_segments, reference_segments), (reference_segments, predicted_segments)):
        points, segment_weights = _sample(source, sample_step)
        endpoints = source.reshape(-1, 2)
        directed = _distances(np.concatenate((points, endpoints)), target)
        distances.append(directed[:len(points)])
        weights.append(0.5 * segment_weights / segment_weights.sum())
        hausdorff = max(hausdorff, float(directed.max()))

    distances = np.concatenate(distances)
    weights = np.concatenate(weights)
    order = np.argsort(distances)
    p95_index = np.searchsorted(np.cumsum(weights[order]), 0.95)
    return ContourError(
        mean=float(np.dot(distances, weights)),
        rms=float(np.sqrt(np.dot(distances**2, weights))),
        p95=float(distances[order[p95_index]]),
        hausdorff=hausdorff,
    )


def compare_profile(field, reference, spacing, *, origin=(0.0, 0.0), sample_step=None, bounds=None):
    """Compare the zero level of a grid field to an observed (x, y) polyline."""
    contours = zero_contours(field, spacing, origin=origin)
    if sample_step is None:
        sample_step = float(np.min(spacing)) / 2.0
    return compare_contours(contours, reference, sample_step=sample_step, bounds=bounds)
