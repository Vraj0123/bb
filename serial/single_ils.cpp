#include <iostream>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

extern "C" {
	void ils_(int* num_threads, int* N, double* mat,  double* vec,  double* rvec);


	// Need the following prototype in case of a zero along the diagonal
	void  dls_( int *threads, int *len, double *a, double *b, double *x );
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

//Code to check for convergence
int converged(int N, double *a, double *b){
	//Check to see if the 2-Norm of the distance between the vectors
	//is within the tolerance
	
	double const TOL = 5.0e-15;
	double sum, maxb, distance;

	maxb = std::fabs(b[0]);
	sum = 0.0;
	for(int i = 0; i < N; i++){
		maxb = std::fmax(maxb, std::fabs(b[i]));
		distance = a[i] - b[i];
		sum += (distance * distance);
	}
	sum = std::sqrt(sum);

	return(sum/maxb < TOL);
}

void ils_( int *threads, int *len,  double *a, double *b, double *x ){

	int i, j, k, N = *len, iteration;
	double *x0;
	double sum1, sum2;
	double ZERO = 0.0;
	int iteration_max = 2000;

	if(!zerosAlongDiagonal(N, a)){
		x0 = (double *) malloc(N * sizeof(double));

		for(i = 0; i < N; i++){
			x[i] = 0.0;
		}

		for(i = 0; i < N; i++){
			x0[i] = b[i];
		}

		iteration_max = std::fmax(iteration_max, N/3);

		iteration = 0;

		while( !converged(N, x, x0) && iteration < iteration_max){
			
			for(i = 0; i < N; i++){
                 	 	x0[i] = x[i];
                	}

			for(i = 0; i < N; i++){
				sum1 = 0.0;

				for(j = 0; j < i; j++){
					sum1 += a[i*N + j] * x0[j];	
				}

				sum2 = 0.0;

				for(j = i+1; j < N; j++){
					sum2 += a[i*N + j] * x0[j];
				}

				x[i] = ( b[i] - sum1 - sum2) / a[i*N + i];
			}

			iteration++;
		}

		free(x0);

		//Print out correct number of floating point operations (O(N) = 2*I*N^2)
		std::cout << "Total Mega-FLOP: " << (2.0 * (double)iteration * (double)N * (double)N) / 1.0e6 << std::endl;

		if ( iteration == iteration_max) {
            		printf(" *** ITERATIVE SOLVER FAILED TO REACH CONVERGENCE AFTER  ***\n");
            		printf(" *** %d ITERATIONS, SWITCHING TO DIRECT SOLVER ***\n", iteration);
            		dls_( threads, len, a, b, x );
        	}

	}

	else{
		printf(" *** FOUND A ZERO ELEMENT ALONG MATRIX DIAGONAL ***\n");
        	printf(" *** SWITCHING TO DIRECT SOLVER FOR PIVOTING   ***\n");
        	dls_( threads, len, a, b, x );
	}
}


