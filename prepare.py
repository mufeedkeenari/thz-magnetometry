"""Read the four measurement tables used here from Koleják et al.'s Zenodo archive."""

import argparse
import hashlib
from io import BytesIO
import json
from pathlib import Path
import re
from urllib.request import Request, urlopen
from zipfile import ZipFile

import numpy as np

DATA = Path(__file__).resolve().parent / "data"


def verify(payload, meta):
    if (len(payload) != meta["bytes"] or hashlib.sha256(payload).hexdigest() != meta["sha256"]
            or "md5:" + hashlib.md5(payload, usedforsecurity=False).hexdigest()
            != meta["publisher_checksum"]):
        raise ValueError("Archive does not match Zenodo 5705210")


def waveform_fields(header):
    columns = header.split("\t")
    if columns[0] != "Time delay (fs)" or len(columns) != 25:
        raise ValueError("Expected delay and 12 pairs of optical channels")
    fields = []
    for i, label in enumerate(columns[1:]):
        match = re.fullmatch(r"E([xy]) \(a\.u\.\): ([-\d.]+) kA/m", label)
        if match is None or match[1] != "xy"[i % 2]:
            raise ValueError("Expected alternating Ex and Ey")
        fields.append(float(match[2]))
    if fields[::2] != fields[1::2]:
        raise ValueError("Optical components have different fields")
    return np.array(fields[::2])


def extract(payload):
    meta = json.loads((DATA / "sources.json").read_text(encoding="utf-8"))
    verify(payload, meta)
    tables = {}
    with ZipFile(BytesIO(payload)) as source:
        for name, digest in meta["members"].items():
            blob = source.read(name)
            if hashlib.sha256(blob).hexdigest() != digest:
                raise ValueError(f"Changed archive member {name}")
            title = Path(name).stem
            if title == "TDS_polarization_rotation":
                fields = waveform_fields(blob.decode("utf-8-sig").splitlines()[0])
            values = np.loadtxt(BytesIO(blob), delimiter="\t", skiprows=1)
            if not np.isfinite(values).all():
                raise ValueError(f"Missing measurement in {name}")
            tables[title] = values
    pulses = tables["TDS_polarization_rotation"]
    return {
        "vsm": tables["VSM_hysteresis_STE"],
        "optical_x": tables["TDS_hysteresis_mx_STE"],
        "optical_y": tables["TDS_hysteresis_my_STE"],
        "delay_fs": pulses[:, 0], "field_kAm": fields,
        "electric_field": pulses[:, 1:].reshape(len(pulses), len(fields), 2),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, help="Use a local Zenodo ZIP without network access")
    parser.add_argument("--output", type=Path, default=Path("output/measurements.npz"))
    args = parser.parse_args()
    if args.archive:
        payload = args.archive.read_bytes()
    else:
        meta = json.loads((DATA / "sources.json").read_text(encoding="utf-8"))
        request = Request(meta["url"] + "?download=1", headers={"User-Agent": "thz-magnetometry/1.0"})
        with urlopen(request, timeout=60) as response:
            payload = response.read(meta["bytes"] + 1)
    arrays = extract(payload)
    reference = DATA / "measurements.npz"
    if reference.exists():
        with np.load(reference, allow_pickle=False) as expected:
            for name, values in arrays.items():
                np.testing.assert_array_equal(values, expected[name], err_msg=name)
        print("All four tables match the bundled measurements.")
    args.output.parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(args.output, **arrays)
    print(f"Wrote {args.output}")


if __name__ == "__main__":
    main()
