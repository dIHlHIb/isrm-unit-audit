"""Parameters shared between optional physical diagnostics."""
from fractions import Fraction as Q
from pathlib import Path
from source import A, D, chunks
import os
import time

out = Path(os.environ["ISRM_OUTPUT"])
S, G, B = map(Q, ("32.0655", "64.0644", "96.0632"))
K = (B/G)**2
layers = ["ground", "low", "high"]


def idle():
    time.sleep(0.001)
