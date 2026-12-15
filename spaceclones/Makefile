PYTHON ?= python
.PHONY: all resume test report

all:
	$(PYTHON) run.py --rebuild
	$(PYTHON) -m pytest -q

resume:
	$(PYTHON) run.py

test:
	$(PYTHON) -m pytest -q

report:
	$(PYTHON) run.py --until FINALISE
