PREFIX ?= $(shell brew --prefix 2>/dev/null || echo /usr/local)
OPT ?= -O3
CPPFLAGS += -I$(PREFIX)/include
LDFLAGS += -L$(PREFIX)/lib
all: arb/solver libbf/solver cln/solver mpfr/solver
arb/solver: solvers.c backend.h
	@mkdir -p $(@D)
	$(CC) $(CPPFLAGS) $(CFLAGS) $(OPT) -std=gnu11 -DUSE_ARB $< $(LDFLAGS) -lflint -lm -o $@
libbf/solver: solvers.c backend.h libbf/libbf.c libbf/cutils.c libbf/libbf.h libbf/cutils.h
	@mkdir -p $(@D)
	$(CC) $(CFLAGS) $(OPT) -std=gnu11 -DUSE_LIBBF solvers.c libbf/libbf.c libbf/cutils.c -lm -o $@
cln/solver: solvers.c backend.h
	@mkdir -p $(@D)
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) $(OPT) -std=c++17 -x c++ -DUSE_CLN $< $(LDFLAGS) -lcln -o $@
mpfr/solver: solvers.c backend.h
	@mkdir -p $(@D)
	$(CC) $(CPPFLAGS) $(CFLAGS) $(OPT) -std=gnu11 -DUSE_MPFR $< $(LDFLAGS) -lmpfr -lgmp -lm -o $@
test: all
	python3 test.py
clean:
	rm -f arb/solver libbf/solver cln/solver mpfr/solver
.PHONY: all test clean
