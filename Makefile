PYTHON ?= python3
WORKERS ?= 4
.PHONY: check reproduce paper
check:
	$(PYTHON) -B experiments/test_model.py -v
	$(PYTHON) -B experiments/verify.py

reproduce:
	$(PYTHON) -B experiments/verify.py --full --workers $(WORKERS)

paper:
	cd paper && for pass in 1 2 3; do pdflatex -no-shell-escape -halt-on-error main.tex || exit 1; done
