# yargla-eht : visualiseur pour YAeHMOP (bind). Compilation :  make   (gfortran >= 9)
# Avec conda :  conda run -n eht make
ifeq ($(origin FC),default)
FC      := gfortran
endif
FFLAGS  ?= -O2 -std=f2018 -Wall -Wno-unused-dummy-argument -Wno-maybe-uninitialized -fimplicit-none -Wno-character-truncation
PREFIX  ?= $(CURDIR)
SHARE   := $(PREFIX)/share
SRC     := src/m_util.f90 src/m_bindout.f90 src/m_kruns.f90 src/m_frag.f90 src/m_tetra.f90 src/m_lobster.f90 src/m_json.f90 src/yargla_eht.F90
OBJ     := $(patsubst src/%,build/%.o,$(basename $(SRC)))

all: bin/yargla-eht

build/%.o: src/%.f90 | build
	$(FC) $(FFLAGS) -Jbuild -c $< -o $@
build/%.o: src/%.F90 | build
	$(FC) $(FFLAGS) -cpp -DTEMPLATE_DEFAULT='"$(SHARE)/yargla_eht_template.html"' -Jbuild -c $< -o $@

build/m_bindout.o: build/m_util.o
build/m_kruns.o: build/m_util.o
build/m_frag.o: build/m_util.o build/m_bindout.o
build/m_lobster.o: build/m_util.o
build/m_json.o: build/m_util.o
build/m_tetra.o: build/m_util.o build/m_bindout.o
build/yargla_eht.o: build/m_util.o build/m_bindout.o build/m_kruns.o build/m_frag.o build/m_tetra.o build/m_lobster.o build/m_json.o

bin/yargla-eht: $(OBJ) | bin
	$(FC) $(FFLAGS) -o $@ $(OBJ)

build bin:
	mkdir -p $@

clean:
	rm -rf build bin

.PHONY: all clean
