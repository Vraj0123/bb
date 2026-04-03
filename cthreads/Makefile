include ../Makefile.inc

# C++ Threads Flags
LOCAL_CFLAGS = $(CFLAGS) -std=c++20 -pthread -lstdc++ -march=skylake-avx512 -ffast-math

OBJS = cpp_bblas.o cpp_dls.o cpp_ils.o
TIME_OBJ = ../lbstime/cwtime.o
LIB = cpp_bblas.a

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
