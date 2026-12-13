# Reproduce the manuscript figures from the data in this repository.
#   make figures   -> paper/figures/output/*.png, *.pdf and *_values.csv
#   make test      -> pytest (includes numerical checks against the manuscript)
PY ?= python3

.PHONY: figures matched test clean

figures:
	$(PY) paper/figures/figure2_effect_heatmaps.py
	$(PY) paper/figures/figure3_operating_points.py
	$(PY) paper/figures/figure4_precision_recall.py
	$(PY) paper/figures/figureS1_reference_configs.py

matched:
	$(PY) scripts/matched_precision.py data/roc/roc_curves_selected.csv.gz -o paper/figures/output/matched_precision_recomputed.csv

test:
	$(PY) -m pytest tests/ -v

clean:
	rm -rf paper/figures/output
