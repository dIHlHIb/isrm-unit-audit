"""Shared inputs for the optional physical comparisons. Use extra.py."""
import fnmatch
import os
import struct
import zlib
from pathlib import Path
from download import FILES, read

D = Path(os.environ["ISRM_INPUT"])
A = D / "scenarios"
chunks = (0, 1101, 2620, 5241, 7859, 9434, 10482)


def names(pattern):
    return (D/k for k in FILES if k.startswith("scenarios/") and fnmatch.fnmatch(Path(k).name, pattern))


def data(name):
    return read("scenarios/"+name, D)


def get(file, url, pair):
    spec = FILES["scenarios/"+file]
    assert spec["url"] == url and spec["range"] == list(pair)
    return data(file)
