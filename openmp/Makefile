include ../Makefile.inc

# OpenMP Flags
LOCAL_CFLAGS = $(CFLAGS) -fopenmp -march=skylake-avx512 -ffast-math

OBJS = omp_bblas.o omp_dls.o omp_ils.o
TIME_OBJ = ../lbstime/cwtime.o
LIB = omp_bblas.a

all: $(LIB)

$(LIB): $(OBJS)
	$(AR) $@ $(OBJS) $(TIME_OBJ)
	$(RANLIB) $@

%.o: %.cpp
	$(CC) $(LOCAL_CFLAGS) -c $<

clean:
	rm -f *.o *.a

pristine: clean
	touch *.cpp
