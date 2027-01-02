FC = gfortran
FFLAGS = -O3 -std=legacy
ifeq ($(OS),Windows_NT)
TARGET = edstat2027.exe
LDFLAGS += -static
else
TARGET = edstat2027.bin
endif

SOURCES = $(wildcard *.f)
.PHONY: all
all: $(TARGET)

$(TARGET): $(SOURCES) edcglobal.h edgglobal.h
	$(FC) $(FFLAGS) $(SOURCES) $(LDFLAGS) -o $@
