"""Directory layout of Chapters 7-8 (single source of truth for every path).

    chapters_07_08_numerics_and_mean_field/
    ├── data/archived/   archived records, byte-identical to the thesis bundle
    ├── source/          original programs (Julia, Octave, Python), unaltered
    ├── src/             scripts that check the records and build the displays
    └── results/         LaTeX tables and vector figures included in the thesis
"""
from pathlib import Path

SECTION = Path(__file__).resolve().parents[1]
DATA = SECTION / 'data' / 'archived'
SOURCE = SECTION / 'source'
RESULTS = SECTION / 'results'
TABLES = RESULTS / 'tables'
FIGURES = RESULTS / 'figures'
