include ../Makefile.inc

all: cwtime.o

cwtime.o: cwtime.cpp
	$(CC) $(CFLAGS) -c cwtime.cpp

clean:
	rm -f *.o

pristine: clean
	touch *.cpp
