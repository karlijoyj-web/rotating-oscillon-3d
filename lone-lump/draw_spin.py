"""Draw four measured equatorial energy slices of the hand-prepared oscillator."""
import argparse
from pathlib import Path
import struct

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parent
TIMES = (1002, 1010, 1018, 1026)


def draw(destination):
    frames = {}
    for path in sorted((ROOT / "slices").glob("chiral_s*.bin")):
        with path.open("rb") as stream:
            n, width, time = struct.unpack("<idd", stream.read(20))
            energy = np.fromfile(stream, "<f8").reshape(n, n)
        frames[time] = energy

    points = np.genfromtxt(ROOT / "runs3d/chiral_112_e05.csv", names=True, delimiter=",")
    moment = (points["Qxx"] - points["Qyy"]) + 2j * points["Qxy"]
    smoothed = np.convolve(moment, np.ones(17) / 17, mode="valid")
    sample_times = points["t"][8:-8]
    average = [np.mean([frames[t-2], frames[t], frames[t+2]], axis=0) for t in TIMES]
    scale = max(frame.max() for frame in average)
    cell = width / n
    coordinates = (np.arange(n) + 0.5 - n / 2) * cell
    fig, axes = plt.subplots(1, 4, figsize=(8.0, 2.08), layout="constrained")
    for axis, time, frame in zip(axes, TIMES, average):
        angle = np.angle(smoothed[sample_times == time].item()) / 2
        axis.imshow(frame, origin="lower", extent=[-width/2, width/2, -width/2, width/2],
                    interpolation="bilinear", cmap="magma", vmin=0, vmax=scale)
        axis.contour(coordinates, coordinates, frame, levels=[0.15*scale, 0.45*scale],
                     colors="#ffe3b1", linewidths=0.8, alpha=0.76)
        x, y = 7.45 * np.cos(angle), 7.45 * np.sin(angle)
        axis.plot([-x, x], [-y, y], color="#72f4e9", lw=1.8, marker="o", ms=3)
        axis.set(xlim=(-10.2, 10.2), ylim=(-10.2, 10.2), xticks=[], yticks=[])
        for spine in axis.spines.values():
            spine.set_visible(False)
        axis.set_title(f"t = {time:,}", color="#233e45", fontsize=11, pad=6)
    fig.savefig(destination, dpi=210, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path, help="output PNG")
    draw(parser.parse_args().output)
