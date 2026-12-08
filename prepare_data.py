"""Extract the 100 field-cycle scans from the Clarke et al. Figshare release."""

import argparse
import hashlib
import io
from pathlib import Path
import re
from zipfile import ZipFile

import numpy as np

SHA256 = "4638e2d5dbccd21cd15d0ea73623d15b53f264b6b1f7cbf3f411c591eb22436d"
DATA = Path(__file__).resolve().parent / "data" / "field-run.npz"


def extract(source, output):
    if hashlib.sha256(source.read_bytes()).hexdigest() != SHA256:
        raise ValueError("Use the original version 1 Figshare archive.")
    with ZipFile(source) as archive:
        files = sorted(name for name in archive.namelist() if re.search(r"_34[0-9]{2}\.xy$", name))
        scans = np.stack([np.loadtxt(io.BytesIO(archive.read(path))) for path in files])
    if scans.shape != (100, 2999, 2) or not np.all(scans[:, :, 0] == scans[0, :, 0]):
        raise ValueError("Expected 100 scans on the same 2,999-bin angular grid.")
    output.parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(output, angle_deg=scans[0, :, 0], intensity=scans[:, :, 1])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("--output", type=Path, default=DATA)
    args = parser.parse_args()
    extract(args.source, args.output)
