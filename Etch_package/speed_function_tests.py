"""Plot the Qin directional etch rate used by the solver."""

import argparse

import numpy as np

if __package__:
    from .etch_rates import qin_etch_speed
else:
    from etch_rates import qin_etch_speed


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", nargs="?", default="qin-speed.png")
    args = parser.parse_args()

    from matplotlib.figure import Figure

    angle = np.linspace(0, 2 * np.pi, 1001)
    nx, ny = np.cos(angle), np.sin(angle)
    speed = -60 * qin_etch_speed(nx, ny)
    figure = Figure(layout="constrained")
    axes = figure.subplots()
    axes.plot(speed * nx, speed * ny)
    axes.set(xlabel="Horizontal rate (nm/min)", ylabel="Vertical rate (nm/min)", aspect="equal")
    axes.grid()
    figure.savefig(args.output, dpi=160)


if __name__ == "__main__":
    main()
