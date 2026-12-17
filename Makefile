#
#	Top-level Makefile for native Monte Carlo builds.
#
#	Build the native Monte Carlo executable with:
#
#		make local-build
#
#	This builds the demo against the host toolchain and the UxHw
#	compatibility shim in `submodules/compat`, rather than for the
#	Signaloid UxHw acceleration platform.
#
#	Other targets:
#	  local-run        - Build and run -S 0 -M, -S 1 -D -V and -S 1 -A
#	  clean            - Remove build artifacts
#

#
#	Include `config.mk` first, so that the variables it sets cannot
#	overwrite the ones this Makefile defines below. `config.mk` is the
#	source list shared with the build for the Signaloid UxHw acceleration
#	platform.
#
include src/config.mk

CC		= gcc

#
#	Use `gnu11` rather than `c11`: the UxHw compatibility shim calls the
#	POSIX `random()` and `srandom()`, which a strict ISO C dialect does
#	not declare. Under `c11` they are implicitly declared as returning
#	`int`, while they in fact return `long`.
#
CFLAGS		= -std=gnu11 -O2 -Isrc/
LDFLAGS		=
LIBS		= -lgsl -lgslcblas -lm

#
#	Platform-specific paths (macOS with MacPorts or Homebrew).
#
UNAME := $(shell uname)
ifeq ($(UNAME), Darwin)
    ifneq ($(wildcard /opt/local/include/gsl),)
        CFLAGS  += -I/opt/local/include
        LDFLAGS += -L/opt/local/lib
    else ifneq ($(wildcard /opt/homebrew/include/gsl),)
        CFLAGS  += -I/opt/homebrew/include
        LDFLAGS += -L/opt/homebrew/lib
    else ifneq ($(wildcard /usr/local/include/gsl),)
        CFLAGS  += -I/usr/local/include
        LDFLAGS += -L/usr/local/lib
    endif
endif

BINARY		= demo-native-mc
SRC_DIR		= src

#
#	`config.mk` omits `uxhw.c`, because the Signaloid UxHw acceleration
#	platform provides the UxHw API natively. The native Monte Carlo build has to
#	compile the compatibility shim in explicitly.
#
PROJECT_C	= $(addprefix $(SRC_DIR)/,$(SOURCES)) $(SRC_DIR)/uxhw.c

PROJECT_C_OBJ	= $(PROJECT_C:.c=.o)

#
#	`-MMD -MP` makes the compiler write a `.d` file next to each object,
#	listing the headers that the object's source includes. The `-include`
#	at the end of this Makefile reads them, so that editing a header
#	rebuilds every object that uses it.
#
DEPFLAGS	= -MMD -MP
PROJECT_C_DEP	= $(PROJECT_C_OBJ:.o=.d)

$(SRC_DIR)/%.o: $(SRC_DIR)/%.c
	$(CC) $(CFLAGS) $(DEPFLAGS) -c $< -o $@

$(BINARY): $(PROJECT_C_OBJ)
	$(CC) $(LDFLAGS) -o $@ $(PROJECT_C_OBJ) $(LIBS)

MC_ITERATIONS	= 10000
INSTANCE	= instances/small_test.bpp

.PHONY: all local-build local-run clean

all: local-build

local-build: $(BINARY)

#
#	Local run: build and execute the minimum energy in Monte Carlo mode
#	(-S 0, benchmarked in signaloid.yaml), all outputs with the decoded
#	minimum configuration and the V-score (-S 1 -D -V), and all outputs
#	with simulated annealing (-S 1 -A).
#
local-run: local-build
	@echo "=== -S 0: Minimum energy ==="
	./$(BINARY) -f $(INSTANCE) -S 0 -M $(MC_ITERATIONS)
	@echo "=== -S 1 -D -V: All outputs, decoded, with V-score ==="
	./$(BINARY) -f $(INSTANCE) -S 1 -D -V
	@echo "=== -S 1 -A: All outputs with simulated annealing ==="
	./$(BINARY) -f $(INSTANCE) -S 1 -A

clean:
	rm -f $(PROJECT_C_OBJ) $(PROJECT_C_DEP) $(BINARY) data.out

#
#	Header dependencies written by `-MMD -MP`, see `DEPFLAGS`. They do not
#	exist before the first build, hence `-include`. They come last, so that
#	none of their rules becomes the default target.
#
-include $(PROJECT_C_DEP)
