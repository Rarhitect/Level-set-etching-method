"""Qin silicon wet-etch benchmark."""

if __package__ in (None, ""):
    # Keep direct execution of the original script working from any directory.
    import sys
    from pathlib import Path

    sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
    __package__ = "Etch_package"

from .etch_geometry import etch_initial_profile
from .etch_rates import QIN_CRYSTAL_BOUNDS, QIN_ETCH_BOUNDS, qin_crystal_speed, qin_etch_speed
from .numerics import evolve

MODELS = {
    "thesis": (qin_etch_speed, QIN_ETCH_BOUNDS),
    "crystal": (qin_crystal_speed, QIN_CRYSTAL_BOUNDS),
}


def run_etch(profile=None, *, duration=30.0, spacing=0.25, model="thesis", on_step=None):
    """Return the evolved field and run statistics. Distances are in nm."""
    if model not in MODELS:
        raise ValueError(f"model must be one of {', '.join(MODELS)}")
    if profile is None:
        profile = etch_initial_profile(spacing=spacing)
    speed, bounds = MODELS[model]
    return evolve(profile, duration, spacing, speed, bounds, gamma=3.0, on_step=on_step)


def etch(profile=None, *, duration=30.0, spacing=0.25, model="thesis"):
    """Return the evolved signed field for an initial signed field."""
    return run_etch(profile, duration=duration, spacing=spacing, model=model).field


if __name__ == "__main__":
    import sys

    from .__main__ import main

    main(["etch", *sys.argv[1:]])
