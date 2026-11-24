# Section 4.7 -- Numerical exploration of the effect of induction.
# Run `make` to regenerate every data file, table and figure, then verify them.

PYTHON ?= python3

.PHONY: all sample exact results verify clean

all: sample exact results verify

sample:            ## (E2) independent seeded sample, 4 500 networks (~5 s)
	$(PYTHON) src/paired_clover.py

exact:             ## (E1) exact law over the 13 122 gauge representatives (~10 s)
	$(PYTHON) src/exact_observables.py

results:           ## tables, figures and numbers47.json (~15 s)
	$(PYTHON) src/make_section47.py

verify:            ## compare every output with checksums.sha256
	$(PYTHON) tests/verify_outputs.py

clean:             ## remove regenerated files (the archived copies are in git)
	rm -f data/generated/*.csv results/tables/*.tex results/figures/*.pdf results/numbers47.json
