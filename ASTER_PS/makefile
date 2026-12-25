TARGETS := astral caster sister caster-dist
PYTHON ?= python
CXX ?= g++
CXXFLAGS ?= -O3 -march=native -std=c++20

.PHONY: all $(TARGETS) clean doc
all: $(TARGETS)

ifeq ($(OS),Windows_NT)
$(TARGETS):
	$(PYTHON) -B build.py $@
clean:
	$(PYTHON) -c "from pathlib import Path; [Path('bin',t+e).unlink(missing_ok=True) for t in '$(TARGETS)'.split() for e in ('.exe','.json')]"
else
astral: CPPFLAGS += -DASTRAL
caster: CPPFLAGS += -DCASTER
sister: CPPFLAGS += -DSISTER
astral caster sister: src/driver.cpp
caster-dist: src/caster-dist.cpp
$(TARGETS):
	mkdir -p bin
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) $< -o bin/$@ $(LDFLAGS) -pthread
clean:
	$(RM) $(addprefix bin/,$(TARGETS))
endif

doc: caster
	$(PYTHON) -c "from pathlib import Path; Path('doc').mkdir(exist_ok=True)"
	bin/caster -H > doc/caster.md
