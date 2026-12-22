"""Reconstruct the numerical panels of FigureS3 from local source tables."""

from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from plot import render, heat, pd, np, BLUE, RED

# Each item specifies a source, operation, variables and optional stratum.
PANELS = [
    ("S3A_cells", "cells", "UMAP_compartment_1 UMAP_compartment_2 state", ""),
    ("S3B_cells", "cells", "UMAP_compartment_1 UMAP_compartment_2 state", ""),
    ("S3C_cells", "cells", "UMAP_compartment_1 UMAP_compartment_2 state", ""),
    ("S3D_cells", "cells", "UMAP_compartment_1 UMAP_compartment_2 state", ""),
    ("S3E_markers", "grid", "state gene pct_expressing", "lineage"),
    ("S3F_coverage", "points", "n_patients_ge10", "major"),
]

if __name__ == "__main__":
    render("FigureS3", PANELS, Path(sys.argv[1]))
