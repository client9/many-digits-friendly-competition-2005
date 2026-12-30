PREFIX ?= $(shell brew --prefix 2>/dev/null || echo /usr/local)
CPPFLAGS += -I$(PREFIX)/include
LDFLAGS += -L$(PREFIX)/lib
CFLAGS += -O2 -std=c11 -Wall -Wextra
LDLIBS += -lmpfi -lmpfr -lgmp -lm
PROGRAMS = $(patsubst %.c,%,$(wildcard c??.c))
all: $(PROGRAMS)
$(PROGRAMS): %: %.c many.h
	$(CC) $(CPPFLAGS) $(CFLAGS) $(LDFLAGS) -o $@ $< $(LDLIBS)
clean:
	rm -f $(PROGRAMS)
.PHONY: all clean
c24: gauss.h

test: all
	python3 test.py
.PHONY: test
