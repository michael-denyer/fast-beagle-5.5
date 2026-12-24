CC ?= cc
CFLAGS ?= -O2 -g
# WERROR= keeps warnings from failing the build. bioconda's own build.sh passes it.
WERROR ?= -Werror
UNAME_S := $(shell uname -s)
# Part of correctness, not tuning: see the plan's Architecture section.
override CFLAGS += -std=c11 -Wall -Wextra $(WERROR) -Wformat -Wformat-security -Wvla -fstack-protector-strong -ffp-contract=off -fno-fast-math -fwrapv -Isrc -Ithird_party/libdeflate
ifeq ($(UNAME_S),Linux)
LAST_OPT := $(lastword $(filter -O -O%,$(CFLAGS)))
ifneq ($(filter -O -O1 -O2 -O3 -Os -Oz -Og -Ofast,$(LAST_OPT)),)
ifeq ($(filter -fsanitize=% -D_FORTIFY_SOURCE%,$(CFLAGS)),)
override CFLAGS += -U_FORTIFY_SOURCE -D_FORTIFY_SOURCE=2
endif
endif
endif
# Honours the `#pragma omp simd` lines on the HMM value loops. It links no OpenMP runtime.
override CFLAGS += -fopenmp-simd
# fdlibm is kept as upstream wrote it; these warnings flag its style, not bugs.
FDLIBM_CFLAGS := -Wno-dangling-else -Wno-sign-compare
# libdeflate 1.25 as plink2 vendors it (bgen=plink2 must compress as plink2 does), built with its own flags.
LIBDEFLATE_CFLAGS := -O2 -fPIC -fstack-protector-strong
JAVA ?= java
JAVAC ?= javac
PREFIX ?= /usr/local
LDLIBS += -lm -pthread
# htslib from Homebrew on macOS; on Linux the system package needs no flags.
# HTSLIB_PREFIX=<dir> uses the htslib in <dir> instead, as the conda build does.
HTSLIB_PREFIX ?= $(shell brew --prefix htslib 2>/dev/null)
ifneq ($(HTSLIB_PREFIX),)
override CFLAGS += -I$(HTSLIB_PREFIX)/include
override LDFLAGS += -L$(HTSLIB_PREFIX)/lib -Wl,-rpath,$(HTSLIB_PREFIX)/lib
endif
LINK = $(CC) $(CFLAGS) $(LDFLAGS) -o $@ $^ -lhts $(LDLIBS)

JCOMPAT_OBJ := $(patsubst src/%.c,build/obj/%.o,$(wildcard src/jcompat/*.c src/jcompat/fdlibm/*.c))
JCOMPAT_FIXTURES := random math numbers utf8 parse parseint pqueue search
LIBDEFLATE_OBJ := $(patsubst %.c,build/obj/%.o,$(wildcard third_party/libdeflate/lib/*.c third_party/libdeflate/lib/*/*.c))
BEAGLE_OBJ := $(sort $(patsubst src/%.c,build/obj/%.o,$(wildcard src/*/*.c)) $(JCOMPAT_OBJ) $(LIBDEFLATE_OBJ))

# Every tests/<package>/<name>_test.c is a unit test, with no entry here or in
# any script. `make check-unit` runs them all, and
# `make check-<package>/<name>_test` runs one.
UNIT_CHECKS := $(patsubst tests/%.c,check-%,$(sort $(wildcard tests/*/*_test.c)))
TEST_BINS := $(patsubst tests/%.c,build/%,$(wildcard tests/*/*_test.c tests/*/*_fixture.c))

.PHONY: all install check-jcompat check-unit $(UNIT_CHECKS) check-records check-bgen-files check-tbi check-tracker-model check-piece-size java-trace clean
.SECONDARY:
.DELETE_ON_ERROR:
all: build/beagle

build/beagle: $(BEAGLE_OBJ)
	$(LINK)

# Installs build/beagle as fast-beagle, since Beagle's own packages install beagle.
install: build/beagle
	install -d $(DESTDIR)$(PREFIX)/bin
	install -m 755 build/beagle $(DESTDIR)$(PREFIX)/bin/fast-beagle

check-jcompat: $(JCOMPAT_FIXTURES:%=build/jcompat/%.diff)

build/obj/jcompat/fdlibm/%.o: src/jcompat/fdlibm/%.c Makefile
	@mkdir -p $(@D)
	$(CC) $(CFLAGS) $(FDLIBM_CFLAGS) -MMD -MP -c -o $@ $<

build/obj/third_party/%.o: third_party/%.c Makefile
	@mkdir -p $(@D)
	$(CC) $(LIBDEFLATE_CFLAGS) -MMD -MP -c -o $@ $<

build/obj/%.o: src/%.c Makefile
	@mkdir -p $(@D)
	$(CC) $(CFLAGS) -MMD -MP -c -o $@ $<

-include $(BEAGLE_OBJ:.o=.d) build/obj-piece1/imp/imputed_writer.d $(TEST_BINS:%=%.d)

# build/beagle with one reference marker per imputation work item, in its own
# object directory so that build/beagle keeps the default.
build/obj-piece1/imp/imputed_writer.o: src/imp/imputed_writer.c Makefile
	@mkdir -p $(@D)
	$(CC) $(CFLAGS) -DPIECE_RECORDS=1 -MMD -MP -c -o $@ $<

build/beagle-piece1: $(filter-out build/obj/imp/imputed_writer.o,$(BEAGLE_OBJ)) build/obj-piece1/imp/imputed_writer.o
	$(LINK)

check-piece-size: build/beagle build/beagle-piece1
	tests/check-piece-size.sh build/beagle build/beagle-piece1

# The program without its main. The linker takes a member only for a symbol that
# is still undefined, so a test that includes a .c file gets no second copy.
build/libbeagle.a: $(filter-out build/obj/main/main.o,$(BEAGLE_OBJ))
	rm -f $@
	$(AR) rcs $@ $^

$(TEST_BINS): build/%: tests/%.c build/libbeagle.a Makefile
	@mkdir -p $(@D)
	$(CC) $(CFLAGS) $(LDFLAGS) -MMD -MP -MF $@.d -MT $@ -o $@ $< build/libbeagle.a -lhts $(LDLIBS)

check-unit: $(UNIT_CHECKS)

$(UNIT_CHECKS): check-%: build/%
	@$(UNIT_ENV) ./$< $(UNIT_ARGS) || { echo "FAIL unit $*"; exit 1; }
	@echo "PASS unit $*"

# Sanitizer options, which other builds ignore. oom_test needs an oversize
# request to return NULL, and reads stderr, so AddressSanitizer's warning about
# that request goes to a file. In the tests without leak checks, util_exit or
# util_oom leaves memory allocated by design.
check-blbutil/oom_test: UNIT_ENV = ASAN_OPTIONS=allocator_may_return_null=1:log_path=build/blbutil/oom_test.asan TSAN_OPTIONS=allocator_may_return_null=1
check-bref/refusals_test check-vcf/vcf_it_test $(filter %/append_failure_test,$(UNIT_CHECKS)): UNIT_ENV = ASAN_OPTIONS=detect_leaks=0

# vcf_index_test writes its synthetic VCFs to the directory it is given.
check-output/vcf_index_test: UNIT_ARGS = build/output/vcf-index
check-output/vcf_index_test: | build/output/vcf-index
build/output/vcf-index:
	mkdir -p $@

check-records: build/output/record_fixture
	python3 -B tests/check_records.py

check-bgen-files: build/output/bgen_files_fixture
	python3 -B tests/check_bgen_files.py

check-tbi: build/beagle build/output/vcf_index_test
	tests/check-tbi.sh

# tests/check_tracker_model.py loads this library through ctypes. The gate
# passes --examples 2000 --random in TRACKER_MODEL_ARGS on its random runs.
TRACKER_FFI := build/beagleutil/libtracker_ffi.$(if $(filter Darwin,$(UNAME_S)),dylib,so)

check-tracker-model: $(TRACKER_FFI)
	uv run --python 3.12 --script tests/check_tracker_model.py $(TRACKER_FFI) $(TRACKER_MODEL_ARGS)

$(TRACKER_FFI): tests/beagleutil/tracker_ffi.c src/beagleutil/comp_hap_queue.c \
        src/blbutil/utilities.c src/jcompat/jrandom.c src/beagleutil/comp_hap_queue.h src/blbutil/utilities.h \
        src/jcompat/jrandom.h Makefile
	@mkdir -p $(@D)
	$(CC) $(CFLAGS) -fPIC -shared -o $@ $(filter %.c,$^)

build/jcompat/classes/JcompatFixtures.class: tests/jcompat/JcompatFixtures.java
	@mkdir -p $(@D)
	$(JAVAC) -d $(@D) $<

build/jcompat/%.java.txt: build/jcompat/classes/JcompatFixtures.class
	$(JAVA) -cp $(<D) JcompatFixtures $* > $@

# Each C fixture must print the Java output exactly. Fixtures with inputs read them from it.
# The diff prints to the log; the .diff file is a stamp written only on a match.
build/jcompat/%.diff: build/jcompat/%_fixture build/jcompat/%.java.txt
	@rm -f $@
	./$< < build/jcompat/$*.java.txt > build/jcompat/$*.c.txt
	diff -u build/jcompat/$*.java.txt build/jcompat/$*.c.txt
	@touch $@
	@echo "PASS jcompat $*"

# The Java source with java/trace.patch applied: dumps trace seams under -Dbeagle.trace=<dir>.
java-trace: build/java-trace/classes/main/Main.class

build/java-trace/classes/main/Main.class: java/trace.patch $(shell find java/src -name '*.java')
	rm -rf build/java-trace
	mkdir -p build/java-trace
	cp -R java/src build/java-trace/src
	patch -d build/java-trace/src -p1 < java/trace.patch
	$(JAVAC) -nowarn -d build/java-trace/classes $$(find build/java-trace/src -name '*.java')

clean:
	rm -rf build
