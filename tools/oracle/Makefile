# BreWeRY oracle (independent of src/; see docs/ORACLE.md).
#   make            optimized build -> ./oracle
#   make asan       AddressSanitizer + UBSan build -> ./oracle-asan
#   make test       engines vs brute force on random tiny references (+ the Python reference)
#   make test-bwa   against bwa 0.7.17: junction windows (tests/junction_test.py), then the rCRS
#                   simulations (tests/bwa_compat.sh)
CXX      ?= g++
CXXFLAGS ?= -O3 -g
WARN      = -std=c++17 -Wall -Wextra -Wpedantic -Wshadow -Wformat=2 -ffp-contract=off
LDLIBS    = -lz -lpthread
SRCS      = oracle.cpp common.cpp io.cpp filter.cpp band_dp.cpp brute.cpp report.cpp
HDRS      = common.hpp io.hpp filter.hpp band_dp.hpp brute.hpp report.hpp

oracle: $(SRCS) $(HDRS)
	$(CXX) $(WARN) $(CXXFLAGS) -o $@ $(SRCS) $(LDLIBS)

oracle-asan: $(SRCS) $(HDRS)
	$(CXX) $(WARN) -O1 -g -fsanitize=address,undefined -fno-sanitize-recover=undefined -o $@ $(SRCS) $(LDLIBS)

asan: oracle-asan

test: oracle
	python3 -I tests/random_test.py --rounds 60 --reads 40 --seed 1 --oracle ./oracle
	python3 -I tests/random_test.py --rounds 21 --reads 8 --seed 2 --pyref --oracle ./oracle

test-bwa: oracle
	python3 -I tests/junction_test.py --seed 1
	bash tests/bwa_compat.sh

clean:
	rm -f oracle oracle-asan

.PHONY: asan test test-bwa clean
