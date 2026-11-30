"""Run the thesis level-set examples on a Cartesian grid."""

import argparse
from pathlib import Path
from time import perf_counter

import numpy as np

from .epitaxy_code import run_epitaxy
from .error_calculations import compare_profile
from .etch_code import MODELS, run_etch
from .etch_geometry import DATA_DIRECTORY, EPITAXY_DOMAIN, read_profile_csv
from .plotting import save_animation, save_profile


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="process", required=True)
    etch = commands.add_parser("etch", help="Qin 30 s silicon wet etch")
    etch.add_argument("--model", choices=MODELS, default="thesis")
    epitaxy = commands.add_parser("epitaxy", help="3C-SiC deposition on a pillar")
    for command, duration, spacing, unit in (
        (etch, 30, 0.25, "nm"),
        (epitaxy, 1200, 1 / 6, "µm"),
    ):
        command.add_argument("--duration", type=float, default=duration, help="time in seconds")
        command.add_argument("--spacing", type=float, default=spacing, help=f"grid spacing in {unit}")
        command.add_argument("--field", type=Path, help="save the signed grid as an .npz archive")
        command.add_argument("--plot", type=Path, help="save the final interface as a figure")
        command.add_argument("--gif", type=Path, help="save an animation of the interface")
        command.add_argument("--compare", action="store_true", help="measure error against the digitized reference")
        command.set_defaults(unit=unit)
    epitaxy.add_argument("--environment", choices=("gas", "plasma"), default="gas")
    args = parser.parse_args(argv)

    reference = bounds = None
    if args.compare:
        if args.process == "etch":
            if args.duration != 30:
                parser.error("the Qin reference is for 30 s")
            reference = read_profile_csv(DATA_DIRECTORY / "Qin2017.csv")
            reference[:, 1] *= -1
            bounds = (None, reference[-1, 0], reference[0, 1], None)
        else:
            if args.duration not in (1200, 3600) or args.environment != "gas":
                parser.error("epitaxy references are for gas deposition at 1200 s or 3600 s")
            filename = "20min.csv" if args.duration == 1200 else "60min.csv"
            reference = read_profile_csv(DATA_DIRECTORY / filename)
            reference[:, 1] = EPITAXY_DOMAIN[0] - reference[:, 1]
            bounds = (reference[0, 0], reference[-1, 0], None, None)

    snapshots = []

    def capture(elapsed, field):
        interval = args.duration / 24
        if not snapshots or elapsed == args.duration or elapsed - snapshots[-1][0] >= interval:
            snapshots.append((elapsed, field.copy()))

    on_step = capture if args.gif else None
    start = perf_counter()
    try:
        if args.process == "etch":
            result = run_etch(
                duration=args.duration, spacing=args.spacing, model=args.model, on_step=on_step
            )
        else:
            result = run_epitaxy(
                duration=args.duration, spacing=args.spacing, environment=args.environment,
                on_step=on_step,
            )
    except ValueError as error:
        parser.error(str(error))
    wall_time = perf_counter() - start
    if reference is not None:
        try:
            comparison = compare_profile(result.field, reference, args.spacing, bounds=bounds)
        except ValueError as error:
            parser.error(str(error))
    rows, columns = result.field.shape
    print(
        f"{args.process}: {rows} × {columns} nodes, {result.steps} steps, "
        f"{result.elapsed_time:g} s simulated in {wall_time:.3f} s"
    )

    if args.field:
        with args.field.open("wb") as output:
            np.savez_compressed(
                output,
                field=result.field,
                spacing=args.spacing,
                time=result.elapsed_time,
                unit=args.unit,
            )
    if args.plot:
        save_profile(
            result.field,
            args.spacing,
            args.plot,
            unit=args.unit,
            elapsed_time=result.elapsed_time,
            reference=reference,
        )
    if args.gif:
        save_animation(snapshots, args.spacing, args.gif, unit=args.unit)
    if reference is not None:
        print(
            f"Contour distance ({args.unit}) — mean {comparison.mean:.3f}, RMS {comparison.rms:.3f}, "
            f"95th percentile {comparison.p95:.3f}, sampled Hausdorff {comparison.hausdorff:.3f}"
        )


if __name__ == "__main__":
    main()
