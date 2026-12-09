"""Real-world SEM optimisation data used as a check on SEM-Twin's recommendations.

Bielicka M., Lubecka M., Wasilewska A., Klekotka U., Kalska-Szostko B., "Optimization of measurement conditions in
SEM microscopy - a case study", Measurement 253, 117513 (2025). FEI Inspect S60 (tungsten filament), SE imaging,
5 / 10 / 12.5 / 15 kV, spot size 3-7, x1000 / x5000 / x15000. Best conditions judged by eye (Table 1).
"""
from __future__ import annotations

import csv
import os

_CSV = os.path.join(os.path.dirname(__file__), "..", "validation", "data", "bielicka2025_optimal_conditions.csv")
CITATION = ("Bielicka et al., Measurement 253, 117513 (2025): FEI Inspect S60 (tungsten), SE imaging of metal "
            "surfaces at 5-15 kV, spot 3-7, x1000-x15000")


def bielicka2025():
    """Rows of the paper's Table 1 (plus the notes on where the text disagrees), keyed by SEM-Twin material name."""
    try:
        with open(_CSV) as f:
            return {r["material_in_semtwin"]: r for r in csv.DictReader(f)}
    except OSError:
        return {}


def literature_for(materials):
    """Measured optimum conditions for any of `materials` that the study covered."""
    table = bielicka2025()
    return [table[m] for m in materials if m in table]
