#
F77 = ifort
FFLAGS = -c -O3 -tpp6
FFLAGS1 = -O3 -tpp6

LIBS = -L/opt/intel/mkl70/lib/32 -lmkl -lguide -lpthread

MYINCLUDE = include.h

TARGET = lin2d
SOURCES := $(wildcard *.f)
OBJECTS := $(SOURCES:.f=.o)

$(TARGET):	$(OBJECTS)
	$(F77) $(FFLAGS1) $(LIBS) $(OBJECTS) -o $(TARGET)

.f.o:
	$(F77) $(FFLAGS) $(MYINCLUDE) $<

clean:
	rm -rf $(OBJECTS) $(TARGET) core *~
#
