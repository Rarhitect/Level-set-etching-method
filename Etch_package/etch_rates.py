"""Directional rates and fluxes for the two thesis benchmarks.

Array coordinates are x along columns and y down rows. For a level set
negative in the solid, input normals point out of the solid. Rates are
negative for removal and positive for growth.
"""

import numpy as np


# Qin TMAH benchmark. Use the axes of thesis Fig. 2.1 and the original code's
# axis rates. The component labels in the two branches of Eq. (2.1) are swapped.
_QIN_X_RATE = 24.0 / 60.0
_QIN_Y_RATE = 30.0 / 60.0
_QIN_DIAGONAL_RATE = 0.5 / 60.0

# Bounds on |∂H/∂p_x| and |∂H/∂p_y| for H(p) = V(p/|p|)|p|, in nm/s.
# On a sector with major-axis speed A and diagonal speed A+B, the largest
# absolute values of each derivative occur at a sector endpoint for these rates.
QIN_ETCH_BOUNDS = (0.70, 0.71)
# For the projected sectors below, the physical minor/major ratio ranges up to
# 1/sqrt(2) in the x sector and sqrt(2) in the y sector. The analytic bounds
# from the same endpoint calculation are approximately (0.5954, 0.8564).
QIN_CRYSTAL_BOUNDS = (0.60, 0.86)

# An orthonormal slice in 3C-SiC crystal coordinates. The active rotation
# about [1,0,-1] takes the upward surface normal to [111] / sqrt(3).
_INV_SQRT_3 = 1.0 / np.sqrt(3.0)
_CRYSTAL_X = np.array([(1.0 + _INV_SQRT_3) / 2.0, -_INV_SQRT_3, (_INV_SQRT_3 - 1.0) / 2.0])
_CRYSTAL_Y = np.full(3, -_INV_SQRT_3)

_R100, _R110, _R111_POS, _R111_NEG = np.array([5.10, 9.78, 6.00, 3.36]) / 3600.0
_SQRT_2 = np.sqrt(2.0)
_SQRT_3 = np.sqrt(3.0)
_MIN_CRYSTAL_RATE = min(_R100, _R110, _R111_POS, _R111_NEG)
_MAX_CRYSTAL_RATE = max(_R100, _R110, _R111_POS, _R111_NEG)

# In an ordered crystal sector, R = (n · numerator) / (n · denominator).
# For unit n, the denominator is at least 1 by the triangle inequality on
# the nonnegative combination of the three unit Miller directions. Convexity
# bounds the norm of numerator - R * denominator at the endpoints of R.
_WEIGHT_COEFFICIENTS = np.array([1.0, _SQRT_2 - 1.0, _SQRT_3 - _SQRT_2])
_MAX_CRYSTAL_RATE_GRADIENT = max(
    np.linalg.norm(
        np.array([_R100, _SQRT_2 * _R110 - _R100, _SQRT_3 * rate_111 - _SQRT_2 * _R110])
        - rate * _WEIGHT_COEFFICIENTS
    )
    for rate in (_MIN_CRYSTAL_RATE, _MAX_CRYSTAL_RATE)
    for rate_111 in (_R111_POS, _R111_NEG)
)
# The radial and angular derivatives of H are orthogonal. Each component of
# ∇H is bounded by its norm. Multiply these bounds by the local flux for growth.
EPITAXY_BOUNDS = (float(np.hypot(_MAX_CRYSTAL_RATE, _MAX_CRYSTAL_RATE_GRADIENT)),) * 2


def _qin_sector(nx, ny):
    x, y = np.broadcast_arrays(np.abs(nx), np.abs(ny))
    major = np.maximum(x, y)
    ratio = np.divide(np.minimum(x, y), major, out=np.zeros_like(major, dtype=float), where=major > 0)
    return x, y, ratio


def qin_etch_speed(nx, ny):
    """Return signed TMAH normal speed in nm/s (thesis §2.3)."""
    x, y, ratio = _qin_sector(nx, ny)
    axis_rate = np.where(x >= y, _QIN_X_RATE, _QIN_Y_RATE)
    return np.where((x > 0) | (y > 0), -(axis_rate + (_QIN_DIAGONAL_RATE - axis_rate) * ratio), 0.0)


def qin_crystal_speed(nx, ny):
    """Return signed TMAH speed with a [110]/[001] crystal-plane projection.

    Hubbard interpolation (Eq. 3.4 in Hubbard 1994) sorts the magnitudes of
    (nx/sqrt(2), nx/sqrt(2), ny) into a ≥ b ≥ c. Its weights for {100}, {110}
    and {111} are (a-b, b-c, c)/a. Since the two horizontal components are
    equal, this reduces to the thesis interpolation after scaling x.
    """
    return qin_etch_speed(np.asarray(nx) / _SQRT_2, ny)


def qin_etch_dissipation(nx, ny):
    """Return axis-wise |∂H/∂p| for the Qin rate, with both sides at diagonal normals."""
    x, y, ratio = _qin_sector(nx, ny)
    denominator = np.hypot(1.0, ratio)
    delta_x = _QIN_DIAGONAL_RATE - _QIN_X_RATE
    delta_y = _QIN_DIAGONAL_RATE - _QIN_Y_RATE
    x_major = (_QIN_X_RATE - delta_x * ratio**3) / denominator
    x_minor = np.abs(_QIN_Y_RATE * ratio + delta_y * (1.0 + 2.0 * ratio**2)) / denominator
    y_major = (_QIN_Y_RATE - delta_y * ratio**3) / denominator
    y_minor = np.abs(_QIN_X_RATE * ratio + delta_x * (1.0 + 2.0 * ratio**2)) / denominator
    seam = np.abs(x - y) <= 1e-12 * np.maximum(x, y)
    alpha_x = np.where(seam, np.maximum(x_major, x_minor), np.where(x > y, x_major, x_minor))
    alpha_y = np.where(seam, np.maximum(y_major, y_minor), np.where(y > x, y_major, y_minor))
    zero = (x == 0) & (y == 0)
    return np.where(zero, QIN_ETCH_BOUNDS[0], alpha_x), np.where(zero, QIN_ETCH_BOUNDS[1], alpha_y)


def _crystal_weights(a, b, c):
    # Expand the direction in unit [001], [101] and [1, ±1, 1] vectors.
    return a - b, _SQRT_2 * (b - c), _SQRT_3 * c


def _crystal_interpolation(a, b, c, negative_polarity):
    w_100, w_110, w_111 = _crystal_weights(a, b, c)
    rate_111 = np.where(negative_polarity, _R111_NEG, _R111_POS)
    weight_sum = w_100 + w_110 + w_111
    rate_sum = w_100 * _R100 + w_110 * _R110 + w_111 * rate_111
    rate = np.divide(rate_sum, weight_sum, out=np.zeros_like(weight_sum), where=weight_sum != 0)
    return rate, rate_111, weight_sum


def epitaxy_crystal_speed(cx, cy, cz):
    """Return the 3C-SiC rate in µm/s for a direction in crystal coordinates.

    Tetrahedral symmetry allows component permutations and an even number of
    sign flips. The magnitudes reduce to ordered a ≥ b ≥ c with the product's
    sign selecting the polar {111} family. The interpolation is homogeneous of
    degree zero, so the direction does not have to be normalized.
    """
    crystal = np.stack(np.broadcast_arrays(cx, cy, cz))
    c, b, a = np.sort(np.abs(crystal), axis=0)
    negative_polarity = np.logical_xor.reduce(crystal < 0, axis=0)
    return _crystal_interpolation(a, b, c, negative_polarity)[0]


def _crystal_slice(nx, ny):
    nx, ny = np.broadcast_arrays(nx, ny)
    component_shape = (3,) + (1,) * nx.ndim
    crystal_x = _CRYSTAL_X.reshape(component_shape)
    crystal_y = _CRYSTAL_Y.reshape(component_shape)
    return nx, ny, crystal_x, crystal_y


def epitaxy_speed(nx, ny):
    """Return the intrinsic 3C-SiC rate in µm/s on the thesis 2D slice (§2.4)."""
    nx, ny, crystal_x, crystal_y = _crystal_slice(nx, ny)
    return epitaxy_crystal_speed(*(crystal_x * nx + crystal_y * ny))


def _epitaxy_partials(nx, ny):
    nx, ny, crystal_x, crystal_y = _crystal_slice(nx, ny)
    crystal = crystal_x * nx + crystal_y * ny
    absolute = np.abs(crystal)
    order = np.argsort(absolute, axis=0)
    c, b, a = np.take_along_axis(absolute, order, axis=0)
    negative = np.logical_xor.reduce(crystal < 0, axis=0)
    rate, rate_111, weight_sum = _crystal_interpolation(a, b, c, negative)

    # Differentiate along the unit circle, then use the radial derivative R
    # and its perpendicular angular derivative to form ∇_p H.
    tangent = crystal_y * nx - crystal_x * ny
    dc, db, da = np.take_along_axis(np.copysign(1.0, crystal) * tangent, order, axis=0)
    dw_100, dw_110, dw_111 = _crystal_weights(da, db, dc)
    numerator = dw_100 * (_R100 - rate) + dw_110 * (_R110 - rate) + dw_111 * (rate_111 - rate)
    angular = np.divide(numerator, weight_sum, out=np.zeros_like(weight_sum), where=weight_sum != 0)
    alpha_x = np.abs(rate * nx - angular * ny)
    alpha_y = np.abs(rate * ny + angular * nx)
    seam = (np.minimum(np.minimum(a - b, b - c), c) <= 1e-12) & (weight_sum > 0)
    return alpha_x, alpha_y, seam


def epitaxy_dissipation(nx, ny):
    """Return axis-wise |∂H/∂p| for unit normals before multiplication by flux.

    At sector boundaries, use the maximum of the analytic derivatives on both
    sides, sampled at tiny angular offsets. Use the global bound at the origin.
    """
    nx, ny = np.broadcast_arrays(nx, ny)
    alpha_x, alpha_y, seam = _epitaxy_partials(nx, ny)
    if np.any(seam):
        alpha_x = np.asarray(alpha_x).copy()
        alpha_y = np.asarray(alpha_y).copy()
        x, y = nx[seam], ny[seam]
        epsilon = 1e-9
        for angle in (-epsilon, epsilon):
            side_x, side_y, _ = _epitaxy_partials(x - angle * y, y + angle * x)
            alpha_x[seam] = np.maximum(alpha_x[seam], side_x)
            alpha_y[seam] = np.maximum(alpha_y[seam], side_y)
    zero = (nx == 0) & (ny == 0)
    return np.where(zero, EPITAXY_BOUNDS[0], alpha_x), np.where(zero, EPITAXY_BOUNDS[1], alpha_y)


def epitaxy_flux(shape, spacing, *, environment="gas", center=5.0, reference_depth=9.0):
    """Return the dimensionless flux on a grid with spacing in µm.

    Spacing may be scalar or (dy, dx). Row and column zero are at depth and
    lateral coordinate zero. The direct flux uses Eq. (3.1) for gas and Eq.
    (3.2) for plasma. The diffusive flux is flat above reference_depth and
    decays exponentially below it (Eqs. (1.32) and (2.9)).
    """
    dy, dx = np.broadcast_to(np.asarray(spacing, dtype=float), (2,))
    if not np.all(np.isfinite([dy, dx, center, reference_depth])) or min(dy, dx) <= 0:
        raise ValueError("Flux coordinates must be finite and grid spacing must be positive")
    rows, columns = shape
    x = np.arange(columns) * dx - center
    depth_below_reference = np.maximum(np.arange(rows) * dy - reference_depth, 0.0)
    if environment == "gas":
        width = 3.1
        direct = (1.0 + np.cos(np.pi * x / width)) / (2.0 * width)
    elif environment == "plasma":
        direct = 3.5 * np.exp(-np.pi * x**2)
    else:
        raise ValueError("Epitaxy environment must be 'gas' or 'plasma'")
    diffuse = np.exp(-0.5 * depth_below_reference)
    return 0.7 * direct[None, :] + 0.3 * diffuse[:, None]
