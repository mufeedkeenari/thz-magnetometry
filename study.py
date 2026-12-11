"""Generate per-field comparisons and the two figures in the README."""

import argparse
import csv
import json
from pathlib import Path

import numpy as np

from figures import draw_loops, draw_pulse
from magnetometry import DATA, DIRECTIONS, analyze, angles


def export(path, comparisons):
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(["sweep", "field_kA_per_m", "method", "vsm_x", "vsm_y",
                         "estimate_x", "estimate_y", "angle_difference_deg"])
        for comparison in comparisons:
            for method, estimate in comparison.estimates.items():
                difference = angles(estimate, comparison.reference)
                for k, h, ref, pred, angle in zip(comparison.leg, comparison.field,
                                                  comparison.reference, estimate, difference,
                                                  strict=True):
                    writer.writerow([DIRECTIONS[k], h, method, *ref, *pred, angle])


def run(path, output):
    report, pulses, sweeps = analyze(path)
    output.mkdir(parents=True, exist_ok=True)
    (output / "summary.json").write_text(json.dumps(report, indent=2, allow_nan=False) + "\n",
                                         encoding="utf-8", newline="\n")
    export(output / "waveforms.csv", [pulses])
    export(output / "sweeps.csv", sweeps)
    draw_loops(pulses, sweeps, output / "reversal.png")
    with np.load(path, allow_pickle=False) as data:
        draw_pulse(data, pulses, output / "pulse.png")
    for name, stats in report["waveforms"].items():
        print(f"{name:20} {stats['mean_deg']:5.2f} deg mean, {stats['vector_rmse']:.3f} vector RMSE")
    print(f"Opposite VSM branch  {report['opposite_branch_control']['mean_deg']:.2f} deg mean")
    for leg, result in report["loops"].items():
        print(f"{leg:20} {result['mean_deg']:5.2f} deg mean, "
              f"{result['max_deg']:.2f} deg maximum at {result['max_at_kAm']:+.3f} kA/m")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, default=DATA)
    parser.add_argument("--output", type=Path, default=Path("output"))
    args = parser.parse_args()
    run(args.data, args.output)
