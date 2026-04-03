F77 = gfortran
F90 = gfortran
CC  = g++
AR  = ar -rc
RANLIB = ranlib

CFLAGS = -O3 -Wall 
FFLAGS = -O3 -cpp -DLS_TEST -DITERATIVE -DDIAGDOM
CLIBS = -lm -lstdc++
