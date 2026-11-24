"""Directory layout of Section 4.7 (single source of truth for every path).

    section_4_7_effect_of_induction/
    ├── src/                 the three scripts and this module
    ├── data/published/      transcription of Tables 1-4 of the published article
    ├── data/generated/      CSV files written by paired_clover.py and
    │                        exact_observables.py
    └── results/             LaTeX tables, vector figures and numbers47.json
                             written by make_section47.py

All scripts resolve paths relative to this file, so they may be launched from
any working directory.
"""
from pathlib import Path

SECTION = Path(__file__).resolve().parents[1]
PUBLISHED = SECTION / 'data' / 'published'
GENERATED = SECTION / 'data' / 'generated'
RESULTS = SECTION / 'results'
TABLES = RESULTS / 'tables'
FIGURES = RESULTS / 'figures'
