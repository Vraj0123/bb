#include <time.h>
#include <sys/time.h>
#include <stddef.h> /* defines NULL */

double factor = 1.0e-6;

extern "C" {
    double cputime_();
    double walltime_();
    }


double cputime_() 
{
    return  (double) clock() / (double) CLOCKS_PER_SEC;
}

double walltime_()
{
    struct timeval tp;
    int rtn;
    double seconds;

    rtn=gettimeofday(&tp, NULL);

    seconds = tp.tv_sec + factor * tp.tv_usec;

    return  seconds ; 
}


