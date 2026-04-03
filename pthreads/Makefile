include ../Makefile.inc

# Pthreads Flags
LOCAL_CFLAGS = $(CFLAGS) -pthread -march=skylake-avx512 -ffast-math

OBJS = pthreads_bblas.o pthreads_dls.o pthreads_ils.o
TIME_OBJ = ../lbstime/cwtime.o
LIB = pthreads_bblas.a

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
