# SPDX-License-Identifier: Apache-2.0
MPICXX ?= mpicxx
PARMETIS_PREFIX ?= /usr/local
CXXFLAGS ?= -O3 -Wall -Wextra
.PHONY: all
all: emi-partition emi-refine emi-fem

emi-partition: partition.cpp mesh.hpp seed.hpp
	$(MPICXX) $(CPPFLAGS) -I$(PARMETIS_PREFIX)/include $(CXXFLAGS) -std=c++17 partition.cpp $(LDFLAGS) -L$(PARMETIS_PREFIX)/lib -lparmetis -lmetis -o $@

emi-refine: distributed/main.cpp distributed/fields.hpp distributed/refine.hpp distributed/placement.hpp distributed/blocks.hpp mesh.hpp seed.hpp
	$(MPICXX) $(CPPFLAGS) -I$(PARMETIS_PREFIX)/include $(CXXFLAGS) -std=c++17 distributed/main.cpp $(LDFLAGS) -L$(PARMETIS_PREFIX)/lib -lparmetis -lmetis -o $@

emi-fem: distributed/fem/main.cpp distributed/fem/auto/front.hpp distributed/fem/memory/cost.hpp distributed/fem/wait/cost.hpp distributed/fem/profile/cost.hpp distributed/fem/joint/cost.hpp distributed/fem/model.hpp seed.hpp mesh.hpp distributed/fields.hpp
	$(MPICXX) $(CPPFLAGS) -I$(PARMETIS_PREFIX)/include $(CXXFLAGS) -std=c++17 distributed/fem/main.cpp $(LDFLAGS) -L$(PARMETIS_PREFIX)/lib -lparmetis -lmetis -o $@
