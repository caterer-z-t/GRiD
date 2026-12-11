# Builds GRiD's C++ helpers. Requires a C++14 compiler and zlib headers only.
#   make          -> dynamic build (links libz)
#   make static   -> fully static x86-64 binaries (portable fallback)
CXX      ?= g++
CXXFLAGS ?= -O3 -Wall -std=c++14
TARGETS   = normalize_mosdepth find_neighbors
# link the C++ runtime statically so binaries run under an older system libstdc++
LDFLAGS  ?= $(shell echo 'int main(){}' | $(CXX) -x c++ - -static-libstdc++ -static-libgcc -o /dev/null >/dev/null 2>&1 && echo -static-libstdc++ -static-libgcc)

all: $(TARGETS)

%: %.cpp gzstream.h
	$(CXX) $(CXXFLAGS) $< -o $@ $(LDFLAGS) -lz

static: CXXFLAGS += -static
static: clean all

clean:
	rm -f $(TARGETS)

.PHONY: all static clean
