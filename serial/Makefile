include ../Makefile.inc

# Serial Flags
LOCAL_CFLAGS = $(CFLAGS) -march=skylake-avx512 -ffast-math

OBJS = single_bblas.o single_dls.o single_ils.o
TIME_OBJ = ../lbstime/cwtime.o
LIB = single_bblas.a

all: $(LIB)

$(LIB): $(OBJS) $(TIME_OBJ)
	$(AR) $@ $(OBJS) $(TIME_OBJ)
	$(RANLIB) $@

single_bblas.o: single_bblas.cpp
	$(CC) $(LOCAL_CFLAGS) -c single_bblas.cpp

single_dls.o: single_dls.cpp
	$(CC) $(LOCAL_CFLAGS) -c single_dls.cpp

single_ils.o: single_ils.cpp
	$(CC) $(LOCAL_CFLAGS) -c single_ils.cpp

clean:
	rm -f *.o *.a

pristine: clean
	touch *.cpp
