# Chapters 7-8 -- numerical experiments and mean-field closures.
# Run `make` to check the archive, rebuild every table and figure, and verify them.
PYTHON ?= python3

.PHONY: all displays clock archive verify

all: displays clock archive verify

displays:          ## check the archive; tables observed/power/errors; ten figures (~10 s)
	cd src && $(PYTHON) build_results.py

clock:             ## Table tab:pcn-mf-clock (common first factor)
	cd src && $(PYTHON) clock_diagnostic.py

archive:           ## rerun the original mean-field program and compare (~15 s)
	cd src && $(PYTHON) recompute_mean_field.py

verify:            ## SHA-256 comparison with checksums.sha256
	$(PYTHON) tests/verify_outputs.py
