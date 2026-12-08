# Builds GRiD's C++ helpers. Requires a C++14 compiler and zlib headers only.
#   make          -> dynamic build (links libz)
#   make static   -> fully static x86-64 binaries (portable fallback)
CXX      ?= g++
CXXFLAGS ?= -O3 -Wall -std=c++14
TARGETS   = normalize_mosdepth find_neighbors

all: $(TARGETS)

%: %.cpp gzstream.h
	$(CXX) $(CXXFLAGS) $< -o $@ -lz

static: CXXFLAGS += -static
static: clean all

clean:
	rm -f $(TARGETS)

.PHONY: all static clean
