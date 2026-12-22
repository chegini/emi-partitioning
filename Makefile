# SPDX-License-Identifier: Apache-2.0
MPI_DIR := tag_search/load_v2/mpi
PYTHON ?= python3
MPIEXEC ?= mpiexec
export MPIEXEC
.PHONY: all emi-partition emi-refine emi-fem test
all emi-partition emi-refine emi-fem:
	$(MAKE) -C $(MPI_DIR) $@

test: all
	@set -e; for suite in $(MPI_DIR)/test_mpi.py $(MPI_DIR)/distributed/test_refine.py \
	  $(MPI_DIR)/distributed/fem/test_fem.py $(MPI_DIR)/distributed/fem/*/test_*.py; do \
	  echo "Running $$suite"; $(PYTHON) -B "$$suite"; \
	done
