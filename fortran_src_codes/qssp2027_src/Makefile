FC = gfortran
FFLAGS = -O3 -std=legacy -ffixed-line-length-none
ifeq ($(OS),Windows_NT)
TARGET = qssp2027.exe
LDFLAGS += -static
else
TARGET = qssp2027.bin
endif
SOURCES = qpalloc.f $(filter-out qpalloc.f,$(wildcard *.f))
.PHONY: all debug
all: $(TARGET)

$(TARGET): $(SOURCES)
	$(FC) $(FFLAGS) $(SOURCES) $(LDFLAGS) -o $@

debug: $(SOURCES)
	$(FC) -O0 -g -fcheck=all -fbacktrace -std=legacy -ffixed-line-length-none $(SOURCES) $(LDFLAGS) -o debug_$(TARGET)
