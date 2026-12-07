# Makefile for ALLHiC_prune
#
#   make                                # dynamic build against system/conda htslib
#   make HTSLIB_DIR=/path/to/prefix     # dynamic build against a local htslib prefix
#   make STATIC=1 HTSLIB_DIR=...        # fully static build (no runtime libraries)
#   make test HTSLIB_DIR=...            # run the end-to-end test suite
#   make clean
#
# A local htslib prefix must contain include/htslib/*.h and lib/libhts.a.

CXX        ?= g++
CXXFLAGS   ?= -O3 -std=c++11 -Wall -Wextra
CPPFLAGS   ?=
LDFLAGS    ?=

SRC_DIR := src
BIN_DIR := bin
BIN     := $(BIN_DIR)/ALLHiC_prune
SRCS    := $(SRC_DIR)/ALLHiC_prune.cpp $(SRC_DIR)/Prune.cpp
HDRS    := $(SRC_DIR)/Prune.h

# Prefix of an htslib installation (include/ + lib/).
# Leave empty to use a system / conda htslib discovered through pkg-config.
HTSLIB_DIR ?=

# STATIC=1 links every dependency statically (-static).
STATIC ?= 0

# Static archives that the local htslib was built against. Trim this list if
# htslib was configured differently (e.g. "-lz" only for a minimal htslib
# built with --disable-bz2 --disable-lzma --disable-libdeflate).
HTS_STATIC_LIBS ?= -ldeflate -lbz2 -llzma -lz

ifneq ($(strip $(HTSLIB_DIR)),)
  CPPFLAGS += -I$(HTSLIB_DIR)/include
  LDFLAGS  += -L$(HTSLIB_DIR)/lib
  HTS_LIB  := $(HTSLIB_DIR)/lib/libhts.a
else
  CPPFLAGS += $(shell pkg-config --cflags htslib 2>/dev/null)
  HTS_LIB  := $(shell pkg-config --libs htslib 2>/dev/null || echo -lhts)
endif

ifeq ($(STATIC),1)
  LDFLAGS += -static
  LIBS    := $(HTS_LIB) $(HTS_STATIC_LIBS) -lpthread -lm -ldl
else
  LIBS    := $(HTS_LIB) -lz -lpthread
endif

PREFIX ?= /usr/local

.PHONY: all clean test install

all: $(BIN)

$(BIN): $(SRCS) $(HDRS)
	@mkdir -p $(BIN_DIR)
	$(CXX) $(CXXFLAGS) $(CPPFLAGS) $(LDFLAGS) -o $@ $(SRCS) $(LIBS)

test: $(BIN)
	./tests/run_tests.sh $(BIN) "$(HTSLIB_DIR)"

install: $(BIN)
	install -d $(DESTDIR)$(PREFIX)/bin
	install -m 0755 $(BIN) $(DESTDIR)$(PREFIX)/bin/ALLHiC_prune

clean:
	rm -f $(BIN)
