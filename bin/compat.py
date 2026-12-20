"""Small compatibility shim for pyhmmer version differences.

pyhmmer <= 0.11 returns bytes for HMM.name, HMM.accession and Hit.name;
0.12 returns str. Normalise so the pipeline runs on whatever is installed.
"""
from __future__ import annotations


def as_str(value, default=""):
    if value is None:
        return default
    if isinstance(value, bytes):
        return value.decode()
    return str(value)
