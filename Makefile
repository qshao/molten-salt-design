PYTHON ?= python
.DEFAULT_GOAL := verify
export OPENBLAS_NUM_THREADS = 1
export OMP_NUM_THREADS = 1
export PYTHONDONTWRITEBYTECODE = 1
.PHONY: verify test integrity forecast paper catalog revision thermodynamics reproduce check
.PHONY: check-liquidus
check: integrity test verify forecast check-liquidus
	$(PYTHON) tools/revision.py --verify-only
	$(PYTHON) tools/verify_slope.py
check-liquidus:
	cd molten-liquidus-paper && sha256sum --quiet -c SHA256SUMS
	cd molten-liquidus-paper && $(PYTHON) -W error check.py
	cd molten-liquidus-paper && $(PYTHON) -W error paper_check.py
reproduce:
	$(PYTHON) tools/reproduce.py
verify:
	$(PYTHON) -m saltbounds verify
	$(PYTHON) -m saltbounds benchmark
thermodynamics:
	$(PYTHON) tools/audit_thermo.py
test:
	$(PYTHON) -m unittest discover -s tests -v
integrity:
	sha256sum --quiet -c docs/history.sha256
	cd history && sha256sum --quiet -c research-cycles/frozen.sha256
	cd history/research-cycles && sha256sum --quiet -c cycle1.sha256 cycle2.sha256 cycle3.sha256
forecast:
	$(PYTHON) -m saltbounds predict
catalog:
	$(PYTHON) tools/catalog.py
	$(PYTHON) tools/inventory.py
revision:
	$(PYTHON) tools/binaries.py
	$(PYTHON) tools/revision.py
	$(PYTHON) tools/experiments.py
	$(PYTHON) tools/phase.py
	$(PYTHON) tools/verify_slope.py
	$(PYTHON) tools/saturation.py
	$(PYTHON) tools/matched.py
	$(PYTHON) tools/midpoint_liquids.py
	$(PYTHON) tools/audit_thermo.py
paper:
	$(PYTHON) paper/figures.py
	cd paper && export SOURCE_DATE_EPOCH=1797724800 && for file in manuscript supporting; do for pass in 1 2 3; do pdflatex -halt-on-error -interaction=nonstopmode "$$file.tex" > "$$file.build.log" || { tail -25 "$$file.build.log"; exit 1; }; done; done
