"""Compute the exact Euclidean MST using mlpack's dual-tree Boruvka solver."""

import sys
from pathlib import Path

import numpy as np


# Keep the optional mlpack runtime in the project environment.
project = Path(__file__).resolve().parent
sys.path.insert(0, str(project / ".python_emst"))
from mlpack import emst


# Transport doubles in binary so the original projection coordinates are
# preserved. mlpack's Python binding accepts observations in rows.
source, destination = sys.argv[1:]
points = np.fromfile(source, dtype="<f8").reshape(-1, 2)
edges = emst(input_=points)["output"]
if edges.shape != (len(points) - 1, 3):
    raise RuntimeError("Unexpected native Euclidean MST shape")
np.asarray(edges, dtype="<f8").tofile(destination)
