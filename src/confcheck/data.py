"""Download and load the public solubility table.

The file is NOT stored in this repository. It is fetched once from the address
below and checked against a known SHA-256 fingerprint, so everyone who runs the
analysis is looking at byte-for-byte the same table.
"""
from __future__ import annotations

import hashlib
import urllib.request
from pathlib import Path

import pandas as pd

URL = "https://deepchemdata.s3-us-west-1.amazonaws.com/datasets/delaney-processed.csv"
SHA256 = "8c06a76f0c6487d29ab0f903e6a7a7139f189ab3c1178f159c8be8964602f189"
DEFAULT_PATH = Path("data") / "delaney-processed.csv"

COL_SMILES = "smiles"
COL_MEASURED = "measured log solubility in mols per litre"
COL_SHIPPED = "ESOL predicted log solubility in mols per litre"


def sha256_of(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(65536), b""):
            h.update(block)
    return h.hexdigest()


def fetch(path: Path = DEFAULT_PATH) -> Path:
    """Download the table if it is not already on disk, then verify it."""
    path = Path(path)
    if not path.exists():
        path.parent.mkdir(parents=True, exist_ok=True)
        req = urllib.request.Request(URL, headers={"User-Agent": "confcheck/0.1"})
        with urllib.request.urlopen(req, timeout=60) as r:
            path.write_bytes(r.read())
    got = sha256_of(path)
    if got != SHA256:
        raise ValueError(
            f"{path} has SHA-256 {got}, expected {SHA256}. "
            "The upstream file changed or the download was corrupted."
        )
    return path


def load(path: Path = DEFAULT_PATH) -> pd.DataFrame:
    """Return the table with three tidy columns: smiles, measured, shipped."""
    raw = pd.read_csv(fetch(path))
    return pd.DataFrame(
        {
            "name": raw["Compound ID"],
            "smiles": raw[COL_SMILES].str.strip(),
            "measured": raw[COL_MEASURED].astype(float),
            "shipped": raw[COL_SHIPPED].astype(float),
        }
    )
