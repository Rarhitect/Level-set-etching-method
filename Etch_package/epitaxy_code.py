"""Directional 3C-SiC epitaxy with a spatial gas or plasma flux."""

if __package__ in (None, ""):
    import sys
    from pathlib import Path

    sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
    __package__ = "Etch_package"

import numpy as np

from .etch_geometry import epitaxy_initial_profile
from .etch_rates import epitaxy_dissipation, epitaxy_flux, epitaxy_speed
from .numerics import evolve


def run_epitaxy(profile=None, *, duration=1200.0, spacing=1 / 6, environment="gas", on_step=None):
    """Return the evolved field and run statistics. Distances are in µm."""
    if profile is None:
        profile = epitaxy_initial_profile(spacing=spacing)
    else:
        profile = np.asarray(profile)
    flux = epitaxy_flux(profile.shape, spacing, environment=environment)
    return evolve(
        profile, duration, spacing, epitaxy_speed, epitaxy_dissipation,
        flux=flux, on_step=on_step,
    )


def epitaxy(profile=None, *, duration=1200.0, spacing=1 / 6, environment="gas"):
    """Return the evolved field for an initial signed field."""
    return run_epitaxy(
        profile, duration=duration, spacing=spacing, environment=environment
    ).field


if __name__ == "__main__":
    import sys

    from .__main__ import main

    main(["epitaxy", *sys.argv[1:]])
