"""Integrate the periodic rate along recorded clocks and time the polynomial crossing."""
import argparse
import csv
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ARCHIVE = HERE.parents[1]
PROXIES = ("moment_omega", "energy15_omega", "energy22_omega")


def read_windows(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


def selected(rows, model, grid, width):
    return [row for row in rows if row["model"] == model and row["kind"] == "3D"
            and row["grid"] == str(grid) and int(row["width"]) == width]


def column(rows, name):
    return np.asarray([float(row[name]) for row in rows])


def curve(path):
    records = sorted((json.loads(line) for line in path.read_text().splitlines()),
                     key=lambda row: row["omega"])
    return (np.asarray([row["omega"] for row in records]),
            np.asarray([row.get("spin_rate", np.nan) for row in records]))


def checked_interp(x, xp, yp):
    if np.min(x) < xp[0] or np.max(x) > xp[-1]:
        raise ValueError("Comparison extends past the recorded range")
    answer = np.interp(x, xp, yp)
    if not np.all(np.isfinite(answer)):
        raise ValueError("An unresolved scan point brackets the requested frequency")
    return answer


def integrated(rows, results):
    for grid in (112, 144, 192, 256):
        windows = selected(rows, "monodromy", grid, 200)
        time = column(windows, "time")
        omega = column(windows, "center_omega")
        spin = column(windows, "mean_spin")
        for start, stop in ((500, 1500), (3500, 4350)):
            if time[-1] < stop:
                continue
            keep = (time >= start) & (time <= stop)
            t = time[keep]
            if (t[0], t[-1]) != (start, stop):
                raise ValueError("Missing endpoint")
            for radius in (32, 40, 48):
                knots, rates = curve(results / f"mono-R{radius}.jsonl")
                try:
                    values = checked_interp(omega[keep], knots, rates)
                    prediction = np.exp(np.trapezoid(values, t))
                except ValueError:
                    # A failed background leaves a gap. The other radii still have coverage.
                    prediction = None
                yield dict(grid=grid, radius=radius, start=start, stop=stop,
                           omega_start=omega[keep][0], omega_stop=omega[keep][-1],
                           predicted_spin_ratio=prediction,
                           observed_mean_spin_ratio=spin[keep][-1]/spin[keep][0])


def upper_edge(path):
    frequencies, rates = curve(path)
    j, = np.flatnonzero((rates[:-1] > 0) & (rates[1:] < 0))
    return frequencies[j] - rates[j] * np.diff(frequencies)[j] / np.diff(rates)[j]


def turnover(rows, edge):
    for grid in (180, 192, 240):
        path = ARCHIVE/"flat-space-potentials"/"half-seed"/f"independent{grid}-long.csv"
        raw = np.genfromtxt(path, names=True, delimiter=",")
        peak = np.argmax(raw["L15"])
        peak_time = raw["t"][peak]
        t, spin = raw["t"][1:], raw["L15"][1:]
        count = round(2*np.pi / edge / np.median(np.diff(t)))
        smooth = np.convolve(spin, np.ones(count)/count, mode="valid")
        centers = (t[:len(smooth)]+t[count-1:])/2
        smooth_peak = centers[np.argmax(smooth)]
        quadratic_peak = None
        if grid in (192, 240):
            local = (t>=1150) & (t<=1300)
            origin = np.mean(t[local])
            a, b, _ = np.polyfit(t[local]-origin, spin[local], 2)
            quadratic_peak = origin-b/(2*a)
        for width in (100, 200):
            windows = selected(rows, "phi6", grid, width)
            t = column(windows, "time")
            slope = column(windows, "spin_rate")
            j = np.flatnonzero((slope[:-1]>0) & (slope[1:]<=0))[0]
            first_downturn = t[j] - slope[j]*np.diff(t)[j]/np.diff(slope)[j]
            for proxy in PROXIES:
                omega = column(windows, proxy)
                hits = np.flatnonzero((omega[:-1] < edge) & (omega[1:] >= edge))
                first = None
                if len(hits):
                    i = hits[0]
                    first = t[i] + (edge-omega[i]) * np.diff(t)[i] / np.diff(omega)[i]
                at_peak = checked_interp(peak_time, t, omega) if t[0] <= peak_time <= t[-1] else None
                yield dict(grid=grid, width=width, proxy=proxy, edge_omega=edge,
                           crossing_count=len(hits), first_crossing_time=first,
                           spin_max_time=peak_time, max_at_endpoint=int(peak == len(raw)-1),
                           omega_at_max=at_peak, max_minus_crossing=peak_time-first if len(hits) else None,
                           one_beat_max_time=smooth_peak, quadratic_max_time=quadratic_peak,
                           first_downturn_time=first_downturn)


def polynomial_integrals(rows, results):
    knots, rates = curve(results/"phi-standingfine.jsonl")
    for grid in (180, 192, 240):
        windows = selected(rows, "phi6", grid, 200)
        time = column(windows, "time")
        spin = column(windows, "mean_spin")
        for proxy in PROXIES:
            omega = column(windows, proxy)
            for start, stop in ((500, 1100), (1100, 1200), (1200, 1250)):
                keep = (time >= start) & (time <= stop)
                values = checked_interp(omega[keep], knots, rates)
                yield dict(grid=grid, proxy=proxy, start=start, stop=stop,
                           predicted_spin_ratio=np.exp(np.trapezoid(values, time[keep])),
                           observed_mean_spin_ratio=spin[keep][-1]/spin[keep][0])


def calibration(rows):
    for grid in (112, 144, 192, 256):
        records = selected(rows, "monodromy", grid, 200)
        center = column(records, "center_omega")
        for proxy in PROXIES:
            err = abs(column(records, proxy)-center)
            yield dict(grid=grid, width=200, proxy=proxy, windows=len(err),
                       median_omega_error=np.median(err), max_omega_error=np.max(err))


def write(path, records):
    records = list(records)
    with path.open("x", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=records[0].keys(), lineterminator="\n")
        writer.writeheader()
        writer.writerows(records)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path, help="Directory for the comparison tables")
    parser.add_argument("--results", type=Path, default=HERE/"results")
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    records = read_windows(args.results/"windows.csv")
    edge = upper_edge(args.results/"phi-fine-window.jsonl")
    write(args.output/"integrals.csv", integrated(records, args.results))
    write(args.output/"phi-integrals.csv", polynomial_integrals(records, args.results))
    write(args.output/"turnover.csv", turnover(records, edge))
    write(args.output/"clock-calibration.csv", calibration(records))


if __name__ == "__main__":
    main()
