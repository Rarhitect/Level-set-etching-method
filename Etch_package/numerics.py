"""Explicit 2D level-set evolution on a rectangular Cartesian grid."""

from collections.abc import Callable
from dataclasses import dataclass
from math import isfinite

import numpy as np
from scipy.ndimage import maximum_filter


@dataclass(frozen=True)
class Evolution:
    field: np.ndarray
    elapsed_time: float
    steps: int


def _grid_spacing(spacing):
    dy, dx = np.broadcast_to(np.asarray(spacing, dtype=float), (2,))
    if not (isfinite(dx) and isfinite(dy) and dx > 0 and dy > 0):
        raise ValueError("spacing must be positive and finite")
    return float(dy), float(dx)


def _differences(field, dy, dx, backward_x, forward_x, backward_y, forward_y):
    # Linear continuation at the box edges preserves affine level sets.
    np.subtract(field[:, 1:], field[:, :-1], out=backward_x[:, 1:])
    backward_x[:, 1:] /= dx
    backward_x[:, 0] = backward_x[:, 1]
    forward_x[:, :-1] = backward_x[:, 1:]
    forward_x[:, -1] = backward_x[:, -1]

    np.subtract(field[1:, :], field[:-1, :], out=backward_y[1:, :])
    backward_y[1:, :] /= dy
    backward_y[0, :] = backward_y[1, :]
    forward_y[:-1, :] = backward_y[1:, :]
    forward_y[-1, :] = backward_y[-1, :]


def evolve(
    profile: np.ndarray,
    duration: float,
    spacing: float | tuple[float, float],
    speed: Callable,
    dissipation: tuple[float, float] | Callable,
    *,
    flux: float | np.ndarray = 1.0,
    gamma: float = 1.0,
    cfl: float = 0.5,
    on_step: Callable[[float, np.ndarray], None] | None = None,
) -> Evolution:
    """Evolve a field with negative solid and positive exterior.

    Spacing is scalar or (dy, dx). The speed function takes unit normal
    components (nx, ny), with x along columns and y along rows, and returns
    signed length per unit time. Dissipation is either global componentwise
    bounds (alpha_x, alpha_y), or a function of (nx, ny) giving local absolute
    Hamiltonian derivatives. Local estimates are maximized over a 3x3 stencil.
    A time-independent flux scales both the speed and the derivatives.
    The optional callback receives the time and a read-only view of the grid.
    Copy the view to retain a snapshot.
    """
    field = np.array(profile, dtype=float, order="C", copy=True)
    if field.ndim != 2 or min(field.shape) < 2 or not np.isfinite(field).all():
        raise ValueError("profile must be a finite 2D array with at least two nodes per axis")
    if not isfinite(duration) or duration < 0:
        raise ValueError("duration must be finite and nonnegative")
    dy, dx = _grid_spacing(spacing)
    if not isfinite(gamma) or gamma < 1 or not 0 < cfl <= 1:
        raise ValueError("gamma must be at least one and CFL must be in (0, 1]")
    flux = np.asarray(flux, dtype=float)
    if flux.ndim:
        flux = np.broadcast_to(flux, field.shape)
    if not np.isfinite(flux).all() or np.any(flux < 0):
        raise ValueError("flux must be finite and nonnegative")

    local = callable(dissipation)
    if not local:
        alpha_x, alpha_y = dissipation
        if not all(isfinite(alpha) and alpha >= 0 for alpha in (alpha_x, alpha_y)):
            raise ValueError("global dissipation bounds must be finite and nonnegative")
        alpha_x = gamma * flux * alpha_x
        alpha_y = gamma * flux * alpha_y
        cfl_rate = np.max(alpha_x / dx + alpha_y / dy)

    if on_step is not None:
        view = field.view()
        view.flags.writeable = False
        on_step(0.0, view)
    if duration == 0:
        return Evolution(field, 0.0, 0)

    backward_x, forward_x, backward_y, forward_y, nx, ny, magnitude, rhs = (
        np.empty_like(field) for _ in range(8)
    )
    elapsed = 0.0
    steps = 0
    while elapsed < duration:
        _differences(field, dy, dx, backward_x, forward_x, backward_y, forward_y)
        np.add(backward_x, forward_x, out=nx)
        np.add(backward_y, forward_y, out=ny)
        nx *= 0.5
        ny *= 0.5
        np.hypot(nx, ny, out=magnitude)
        nonzero = magnitude > 0
        np.divide(nx, magnitude, where=nonzero, out=nx)
        np.divide(ny, magnitude, where=nonzero, out=ny)

        np.multiply(speed(nx, ny), magnitude, out=rhs)
        rhs *= flux
        if local:
            slope_x, slope_y = dissipation(nx, ny)
            alpha_x = gamma * maximum_filter(flux * slope_x, size=3, mode="nearest")
            alpha_y = gamma * maximum_filter(flux * slope_y, size=3, mode="nearest")
            cfl_rate = np.max(alpha_x / dx + alpha_y / dy)

        # Reuse one-sided slope buffers once the central gradient is available.
        forward_x -= backward_x
        forward_y -= backward_y
        forward_x *= alpha_x
        forward_y *= alpha_y
        forward_x += forward_y
        forward_x *= 0.5
        rhs -= forward_x

        remaining = duration - elapsed
        max_update = np.max(np.abs(rhs))
        if not isfinite(cfl_rate) or not isfinite(max_update):
            raise FloatingPointError("non-finite Hamiltonian or dissipation")
        if max_update == 0:
            if on_step is not None:
                on_step(duration, view)
            break
        dt = min(remaining, cfl / cfl_rate) if cfl_rate > 0 else remaining
        if elapsed + dt <= elapsed:
            raise FloatingPointError("the CFL time step cannot advance simulation time")
        rhs *= dt
        field -= rhs
        steps += 1
        elapsed = duration if dt == remaining else elapsed + dt
        if on_step is not None:
            on_step(elapsed, view)

    return Evolution(field, duration, steps)
