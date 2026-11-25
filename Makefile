# Reproduce all computational material of the thesis, in chapter order.
PYTHON ?= python3
S47 = boolean_networks/chapter_04_clover_networks/section_4_7_effect_of_induction
P56 = piecewise_contractive_networks/chapters_05_06_exact_symbolic_dynamics
P78 = piecewise_contractive_networks/chapters_07_08_numerics_and_mean_field

.PHONY: all part1 part2-theory part2-numerics
all: part1 part2-theory part2-numerics

part1:            ## Chapter 4, Section 4.7
	$(MAKE) -C $(S47) PYTHON=$(PYTHON)

part2-theory:     ## Chapters 5-6, exact verification of the examples
	$(MAKE) -C $(P56) PYTHON=$(PYTHON)

part2-numerics:   ## Chapters 7-8, tables, figures and archive checks
	$(MAKE) -C $(P78) PYTHON=$(PYTHON)
