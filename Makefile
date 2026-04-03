include Makefile.inc

# Paths to all bblas libraries
LIB_S = serial/single_bblas.a
LIB_P = pthreads/pthreads_bblas.a
LIB_O = openmp/omp_bblas.a
LIB_C = cthreads/cpp_bblas.a

# Library choice
LIB_CHOICE ?= cthreads#

ifeq ($(LIB_CHOICE), serial)
    TARGET_LIB = $(LIB_S)
    EXTRA_FLAGS = 
else ifeq ($(LIB_CHOICE), pthreads)
    TARGET_LIB = $(LIB_P)
    EXTRA_FLAGS = -pthread
else ifeq ($(LIB_CHOICE), openmp)
    TARGET_LIB = $(LIB_O)
    EXTRA_FLAGS = -fopenmp
else ifeq ($(LIB_CHOICE), cthreads)
    TARGET_LIB = $(LIB_C)
    EXTRA_FLAGS = -pthread
endif

all: libs drivers

#Gives library building task to subdirectories
libs:
	$(MAKE) -C lbstime
	$(MAKE) -C serial
	$(MAKE) -C pthreads
	$(MAKE) -C openmp
	$(MAKE) -C cthreads

drivers: driver_c driver_f driver_linear

# Driver compilation
driver_c: driver_c.cpp libs
	$(CC) $(CFLAGS) $(EXTRA_FLAGS) -o driver_c driver_c.cpp $(TARGET_LIB) $(CLIBS)

driver_f: driver_f.f90 libs
	$(F90) $(FFLAGS) $(EXTRA_FLAGS) -o driver_f driver_f.f90 $(TARGET_LIB) $(CLIBS)

driver_linear: driver_linear.f90 libs
	$(F90) $(FFLAGS) $(EXTRA_FLAGS) -o driver_linear driver_linear.f90 $(TARGET_LIB) $(CLIBS)

# Clean
clean:
	$(MAKE) -C lbstime clean
	$(MAKE) -C serial clean
	$(MAKE) -C pthreads clean
	$(MAKE) -C openmp clean
	$(MAKE) -C cthreads clean
	rm -f *.o *.a

# Pristine
pristine: clean
	$(MAKE) -C lbstime pristine
	$(MAKE) -C serial pristine
	$(MAKE) -C pthreads pristine
	$(MAKE) -C openmp pristine
	$(MAKE) -C cthreads pristine
	rm -f driver_c driver_f driver_linear
	touch *.cpp *.f90














