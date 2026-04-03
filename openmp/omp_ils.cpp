#include <iostream>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <omp.h>

extern "C" {
	void ils_(int* threads , int* N, double* mat,  double* vec,  double* rvec);


	// Need the following prototype in case of a zero along the diagonal
	void  dls_( int *threads, int *N, double *a, double *b, double *x );
}


//Code to check for zeros along the diagonal
int zerosAlongDiagonal(int N, double *a){
	
	double ZERO = 0.0;

	for(int i = 0; i < N; i++){
		if(std::fabs(a[i + N*i]) == ZERO){
			return 1;
		}
	}
	return 0;
}

void ils_(int *threads, int *n, double *a, double *b, double *x){
    int N = *n;
    int iteration = 0 ,iteration_max = std::fmax(2000, N/3);
    int convergence = 0;
    double const TOL = 5.0e-15;
    double *x0 = (double *) malloc(N * sizeof(double));
    double maxb = 0.0;
    double distanceSquared, distance, sum, diag, diag_val;
    
    omp_set_num_threads(*threads);

    if(zerosAlongDiagonal(N, a)){
        printf(" *** FOUND A ZERO ELEMENT ALONG MATRIX DIAGONAL ***\n");
        printf(" *** SWITCHING TO DIRECT SOLVER FOR PIVOTING      ***\n");
        dls_(threads, n, a, b, x);
        return;
    }

    // Initialize x and calculate maxb once
    #pragma omp parallel for reduction(max:maxb)
    for(int i = 0; i < N; i++){
        x[i] = 0.0;
        x0[i] = b[i];
        if(std::fabs(b[i]) > maxb){
	       	maxb = std::fabs(b[i]);
	}
    }

    while(!convergence && iteration < iteration_max){
        distanceSquared = 0.0;
	
	#pragma omp parallel for reduction(+:distanceSquared) private(sum, diag, diag_val, distance)
        for(int i = 0; i < N; i++){
            sum = 0.0;
            diag = a[i*N + i];
	    diag_val = diag * x0[i];

            for(int j = 0; j < N; j++){
                sum += a[i*N + j] * x0[j];
            }
	    	
            x[i] = (b[i] - sum + diag_val) / diag;

            distance = x[i] - x0[i];
            distanceSquared += distance * distance;
        }

        // Convergence Check
        if (std::sqrt(distanceSquared) / maxb < TOL) {
            convergence = true;
        } else {
            // Prepare for next iteration: Copy x to x0
            // There is an implicit barrier at the end of the previous parallel loop,
            // so we know all x[i] are finished before this copy starts.
            #pragma omp parallel for
            for(int i = 0; i < N; i++) {
                x0[i] = x[i];
            }
            iteration++;
        }
    }

    free(x0);

    //Print out correct number of floating point operations (O(N) = 2*I*N^2)
		std::cout << "Total Mega-FLOP: " << (2.0 * (double)iteration * (double)N * (double)N) / 1.0e6 << std::endl;


    if (!convergence) {
        printf(" *** ITERATIVE SOLVER FAILED TO REACH CONVERGENCE AFTER ***\n");
        printf(" *** %d ITERATIONS, SWITCHING TO DIRECT SOLVER ***\n", iteration);
        dls_(threads, n, a, b, x);
    }
}

