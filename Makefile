# Reproducible build and verification Makefile for:
# Exact Superradiant Instability Mode Count for a Charged Klein-Gordon Field
# in a Subextremal Reissner-Nordstrom Black-Hole Cavity

CC      := gcc
PYTHON  := python3
CFLAGS_BASE := -std=c99 -Wall -Wextra -Werror \
               -fno-fast-math -ffp-contract=off -frounding-math \
               -mno-fma -mno-80387 -fno-builtin -fno-math-errno

BIN_O0  := results/cert_rn_cavity_O0
BIN_O2  := results/cert_rn_cavity_O2
BIN_SAN := results/cert_rn_cavity_san

.PHONY: all build audit spot parity corridor verify-mpmath verify-decimals verify-lean figures check-sums verify clean

all: build audit parity

build: $(BIN_O0) $(BIN_O2) $(BIN_SAN)

$(BIN_O0): code/cert_rn_cavity.c code/rn_interval.h
	$(CC) $(CFLAGS_BASE) -O0 -o $@ code/cert_rn_cavity.c

$(BIN_O2): code/cert_rn_cavity.c code/rn_interval.h
	$(CC) $(CFLAGS_BASE) -O2 -o $@ code/cert_rn_cavity.c

$(BIN_SAN): code/cert_rn_cavity.c code/rn_interval.h
	$(CC) $(CFLAGS_BASE) -O1 -fsanitize=undefined,address -fno-sanitize-recover=all -o $@ code/cert_rn_cavity.c

spot: $(BIN_O0) $(BIN_O2) $(BIN_SAN)
	./$(BIN_O0) --spot > results/spot_O0.txt
	./$(BIN_O2) --spot > results/spot_O2.txt
	ASAN_OPTIONS=detect_leaks=0 ./$(BIN_SAN) --spot > results/spot_san.txt

audit: $(BIN_O0) $(BIN_O2) $(BIN_SAN)
	objdump -d $(BIN_O0) | grep -E 'v?(fmadd|fmsub|fnmadd|fnmsub)' && exit 1 || true
	objdump -d $(BIN_O2) | grep -E 'v?(fmadd|fmsub|fnmadd|fnmsub)' && exit 1 || true

parity: spot audit
	cmp results/spot_O0.txt results/spot_O2.txt
	cmp results/spot_O2.txt results/spot_san.txt
	sha256sum results/spot_O0.txt results/spot_O2.txt results/spot_san.txt

corridor: $(BIN_O2)
	./$(BIN_O2) --corridor > results/corridor_all.txt

verify-mpmath:
	$(PYTHON) -B code/mpmath_crosscheck.py > results/mpmath_crosscheck.txt

verify-decimals:
	$(PYTHON) -B code/check_outward_decimals.py --self-test > results/outward_decimals.txt

verify-lean:
	cd lean && lake build && lake env leanchecker RNCavity && lake env lean AxiomsCheck.lean

figures:
	$(PYTHON) -B figures/make_figures.py

verify:
	bash verify.sh

clean:
	rm -f $(BIN_O0) $(BIN_O2) $(BIN_SAN)
