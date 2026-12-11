"""Turn signed THz signals into in-plane vectors and compare like sweep directions."""

from dataclasses import dataclass
from pathlib import Path

import numpy as np

DATA = Path(__file__).resolve().parent / "data" / "measurements.npz"
DIRECTIONS = ("descending", "ascending")
DELAY_FS = 2060


@dataclass(frozen=True)
class Branch:
    field: np.ndarray
    values: np.ndarray

    def at(self, field):
        """Interpolate only within the measured part of this branch."""
        field = np.atleast_1d(field)
        if np.any((field < self.field[0]) | (field > self.field[-1])):
            raise ValueError("Requested field outside the measured branch")
        return np.column_stack([np.interp(field, self.field, y) for y in self.values.T])


def split_sweep(table):
    """Split in acquisition order, then average duplicate fields within each leg."""
    turn = int(np.argmin(table[:, 0]))
    if turn == 0 or turn == len(table) - 1:
        raise ValueError("Expected a negative-field turnaround")
    branches = []
    for rows in (table[:turn + 1], table[turn:]):
        field, group = np.unique(rows[:, 0], return_inverse=True)
        values = np.zeros((len(field), table.shape[1] - 1))
        np.add.at(values, group, rows[:, 1:])
        branches.append(Branch(field, values / np.bincount(group)[:, None]))
    return branches


def saturation(branches):
    """Get the center and half-difference of the two saturation plateaus."""
    field = np.concatenate([b.field for b in branches])
    values = np.vstack([b.values for b in branches])
    tails = []
    for sign in (1, -1):
        mask = (8 <= sign * field) & (sign * field <= 16)
        if not mask.any():
            raise ValueError("Missing saturation plateau")
        tails.append(values[mask].mean(axis=0))
    positive, negative = tails
    return (positive + negative) / 2, (positive - negative) / 2


def normalized(branches, center, gain):
    if gain <= 0 or not np.isfinite(gain):
        raise ValueError("Expected positive longitudinal gain")
    return [Branch(b.field, (b.values - center) / gain) for b in branches]


@dataclass
class Loops:
    vsm: list[Branch]
    optical_x: list[Branch]
    optical_y: list[Branch]
    calibration: dict

    def optical(self, field, leg):
        return np.column_stack((self.optical_x[leg].at(field), self.optical_y[leg].at(field)))


def calibrate_loops(data):
    vsm, x, y = [split_sweep(data[key]) for key in ("vsm", "optical_x", "optical_y")]
    v0, dv = saturation(vsm)
    x0, _ = saturation(x)
    y0, dy = saturation(y)
    # One longitudinal gain per instrument preserves the relative component scale.
    return Loops(normalized(vsm, v0, dv[1]), normalized(x, x0, dy[0]), normalized(y, y0, dy[0]),
                 {"vsm_center": v0.tolist(), "vsm_gain": float(dv[1]),
                  "optical_center": [float(x0[0]), float(y0[0])], "optical_gain": float(dy[0])})


def ideal_rotation(field, leg):
    """Ideal coherent rotation on the hard axis, with anisotropy field 5 kA/m."""
    my = np.clip(field / 5.0, -1, 1)
    mx = (1 - 2 * leg) * np.sqrt(1 - my**2)
    return np.column_stack((mx, my))


def reduce_pulses(delay, field, voltage):
    """The two saturation pulses alone set the gain and projection template."""
    high, low = int(np.argmax(field)), int(np.argmin(field))
    if voltage.shape != (len(delay), len(field), 2) or high != 0 or not 0 < low < len(field) - 1:
        raise ValueError("Expected descending then ascending Ex, Ey pairs")
    sample, = np.flatnonzero(delay == DELAY_FS)
    keep = np.ones(len(field), dtype=bool)
    keep[[high, low]] = False
    leg = (np.arange(len(field)) > low).astype(int)

    def signed(v):
        gain = (v[high, 0] - v[low, 0]) / 2
        if gain <= 0:
            raise ValueError("Check electric-field polarity")
        # Recorded lead polarities give (mx, my) proportional to (Ey, Ex).
        return v[keep, ::-1] / gain

    baseline = (delay >= 100) & (delay < 1000)
    ac = voltage - voltage[baseline].mean(axis=0)
    pulse = (delay >= 1200) & (delay <= 3000)
    template = (ac[pulse, high, 0] - ac[pulse, low, 0]) / 2
    projection = np.einsum("t,tni->ni", template, ac[pulse]) / (template @ template)
    estimates = {"signed_sample": signed(voltage[sample]),
                 "baseline_corrected": signed(ac[sample]),
                 "template": projection[keep, ::-1]}
    return field[keep], leg[keep], estimates


def angles(a, b):
    """Shortest unsigned separation of directed vectors, in degrees (0 to 180)."""
    if np.any(np.linalg.norm(a, axis=1) == 0) or np.any(np.linalg.norm(b, axis=1) == 0):
        raise ValueError("Direction is undefined for a zero vector")
    cross = a[:, 0] * b[:, 1] - a[:, 1] * b[:, 0]
    dot = np.sum(a * b, axis=1)
    return np.degrees(np.abs(np.arctan2(cross, dot)))


def metrics(estimate, reference):
    angle = angles(estimate, reference)
    return {"n": len(angle), "mean_deg": float(np.mean(angle)), "median_deg": float(np.median(angle)),
            "max_deg": float(np.max(angle)),
            "vector_rmse": float(np.sqrt(np.mean(np.sum((estimate - reference)**2, axis=1))))}


def switch_bracket(branch, leg):
    """Find the measured interval spanning the transverse sign change near reversal."""
    x = branch.values[:, 0]
    midpoint = (2 * leg - 1) * (branch.field[1:] + branch.field[:-1]) / 2
    changes = (np.signbit(x[:-1]) != np.signbit(x[1:])) & (midpoint >= 1) & (midpoint <= 5)
    index, = np.flatnonzero(changes)
    return branch.field[index:index + 2].tolist()


@dataclass
class Comparison:
    field: np.ndarray
    leg: np.ndarray
    reference: np.ndarray
    estimates: dict[str, np.ndarray]


def compare_waveforms(data, loops):
    field, leg, estimates = reduce_pulses(data["delay_fs"], data["field_kAm"], data["electric_field"])
    reference = np.vstack([loops.vsm[k].at(h) for h, k in zip(field, leg)])
    estimates["optical_loop"] = np.vstack([loops.optical(h, k) for h, k in zip(field, leg)])
    estimates["ideal_rotation"] = ideal_rotation(field, leg)
    return Comparison(field, leg, reference, estimates)


def compare_branch(loops, leg):
    vsm = loops.vsm[leg]
    interior = abs(vsm.field) < 8
    h = vsm.field[interior]
    estimates = {"optical_loop": loops.optical(h, leg), "ideal_rotation": ideal_rotation(h, leg)}
    return Comparison(h, np.full(len(h), leg), vsm.values[interior], estimates)


def analyze(path=DATA):
    with np.load(path, allow_pickle=False) as data:
        loops = calibrate_loops(data)
        sparse = compare_waveforms(data, loops)
    dense = [compare_branch(loops, k) for k in (0, 1)]
    opposite = np.vstack([loops.vsm[1 - k].at(h) for h, k in zip(sparse.field, sparse.leg)])
    report = {"calibration": loops.calibration,
              "opposite_branch_control": metrics(sparse.estimates["signed_sample"], opposite),
              "waveforms": {name: metrics(y, sparse.reference) for name, y in sparse.estimates.items()},
              "loops": {}}
    for k, branch in enumerate(dense):
        estimated = branch.estimates["optical_loop"]
        err = angles(estimated, branch.reference)
        report["loops"][DIRECTIONS[k]] = {
            **metrics(estimated, branch.reference),
            "max_at_kAm": float(branch.field[np.argmax(err)]),
            "vsm_reversal_kAm": switch_bracket(loops.vsm[k], k),
            "optical_reversal_kAm": switch_bracket(loops.optical_x[k], k),
            "ideal_rotation": metrics(branch.estimates["ideal_rotation"], branch.reference),
        }
    return report, sparse, dense
