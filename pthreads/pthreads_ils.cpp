#include <iostream>
#include <cstring>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <pthread.h>

extern "C" {
	void ils_(int* num_threads, int* N, double* mat,  double* vec,  double* rvec);
        void dls_(int* num_threads, int* N, double* mat,  double* vec,  double* rvec);	
}


//---PTHREADS ILS CODE---//

//Reused froms serial code
int zerosAlongDiagonal(int N, double *a){
        double ZERO = 0.0;
        for(int i = 0; i < N; i++){
                if(std::fabs(a[i + N*i]) == ZERO){
                        return 1;
                }
        }
        return 0;
}

//Struct to pass arguments to thread for ils
struct ils_args{
	int N;
	int thread_id;
	int num_threads;
	int startRow;
	int endRow;
	double *a;
	double *b;
	double *x0;
	double *x;
	pthread_barrier_t *barrier;
	double *partialSums;
	double maxb;
	int *convergence;
	int *iteration;
};

void *ils_thread_worker(void *arg){
	
	//Typecast arguments to struct ils_args 
	struct ils_args *thread_args = (struct ils_args *) arg;

	//Unpack arguments
	int N = thread_args -> N;
	int thread_id = thread_args -> thread_id;
	int threads = thread_args -> num_threads;
	int startRow = thread_args -> startRow;
	int endRow = thread_args -> endRow;
	double *a = thread_args -> a;
	double *b = thread_args -> b;
	double *x0 = thread_args -> x0;
	double *x = thread_args -> x;
	pthread_barrier_t *barrier = thread_args -> barrier;
	double *partialSums = thread_args -> partialSums;
        double maxb = thread_args -> maxb;
	//Both convergence and iteration are updated globally across all threads
	
	double TOL = 5.0e-15;
	int iteration_max = std::fmax(2000, N/3);
	double partialSum;
	double partialMax;
	double diag, diag_val;
	double distance; 
	double sum, max; 
	double *temp; //Temporary pointer to swap x and x0 pointers instead of copying data
	
	//While loop shared across all threads	
	while(*(thread_args -> convergence) == 0 && *(thread_args -> iteration) < iteration_max){
	
		partialSum = 0.0;
	
		//Jacobi Reduction Math
		for(int i = startRow; i < endRow; i++){
			
			sum = 0.0;
			diag = a[i*N + i];
			diag_val = diag * x0[i];

			for(int j = 0; j < N; j++){
				sum += a[i*N + j] * x0[j];
			}

			x[i] = (b[i] - sum + diag_val ) / diag;	

			//Calculate local convergence sums and maxs
			distance = x[i] - x0[i];
			partialSum += distance * distance;
		}
		
		//Store partialSum and partialMaxes to shared arrays
		partialSums[thread_id] = partialSum;

		//Barrier 1: Wait for all threads to finish computing reduction math
		// and convergence data
		pthread_barrier_wait(barrier);

		//Thread 0 checks for convergences and updates iteration count
		if(thread_id == 0){
			sum = 0.0;
			max = std::fabs(b[0]);
	
			for(int i = 0; i < threads; i++){
				sum += partialSums[i];
			}

			sum = std::sqrt(sum);

			if( (sum / maxb) < TOL){
				*thread_args -> convergence = 1;
			}

			*thread_args -> iteration += 1;				

		}

		//Barrier 2: Wait for Thread 0 to update convergence and iteration count 
		pthread_barrier_wait(barrier);

		//Eliminate loop required to copy data from x to x0 by swapping pointers instead
		temp = x0;
		x0 = x;
		x = temp;
	}

	free(thread_args);
	pthread_exit(NULL);
}

void ils_(int* num_threads, int* N, double* mat,  double* vec,  double* rvec){
	int n = *N;
	int threads = *num_threads;
	
	if(zerosAlongDiagonal(n, mat)){
		printf(" *** FOUND A ZERO ELEMENT ALONG MATRIX DIAGONAL ***\n");
                printf(" *** SWITCHING TO DIRECT SOLVER FOR PIVOTING   ***\n");
                dls_(num_threads, N, mat, vec, rvec);
                return;
	}
	
	//Allocate memory for thread management and results
	pthread_t *thread_id = (pthread_t *) malloc(threads * sizeof(pthread_t));
	int * rowsPerThread = (int *) malloc(threads * sizeof(int));
	double *x0 = (double *) malloc(n * sizeof(double));
	double *partialSums = (double *) malloc(threads * sizeof(double));
	int convergence = 0;
	int iteration = 0;
	
	//Intialize x0 and x (rvec is x)
	std::memset(rvec, 0, n * sizeof(double));
	double maxb = 0.0, temp;
	for(int i = 0; i < n; i++){
		temp = vec[i];
		x0[i] = temp;
		maxb = std::fmax(maxb, std::fabs(temp));
	}

	//Intialize the pthread barrier
	pthread_barrier_t barrier;
	pthread_barrier_init(&barrier, NULL, threads);

	//Divide rows among threads
	for(int i = 0; i < threads; i++){
		rowsPerThread[i] = n / threads;
	}
	
	//Accounts for remainder rows when rows don't equally divide into threads
	for(int i = 0 ; i < n % threads; i++){
		rowsPerThread[i]++;
	}

	int endRow = 0;
	int startRow;

	for(int i = 0; i < threads; i++){
		startRow = endRow;
		endRow = startRow + rowsPerThread[i];

		struct ils_args *thread_args = (struct ils_args *) malloc(sizeof(struct ils_args));
		thread_args -> N = n;
		thread_args -> thread_id = i;
		thread_args -> num_threads = threads;
        	thread_args -> startRow = startRow;
        	thread_args -> endRow = endRow;
        	thread_args -> a = mat;
        	thread_args -> b = vec;
        	thread_args -> x0 = x0;
		thread_args -> x = rvec;
		thread_args -> barrier = &barrier;
        	thread_args -> partialSums = partialSums;
        	thread_args -> maxb = maxb;
		thread_args -> convergence = &convergence;
		thread_args -> iteration = &iteration;

		pthread_create(thread_id + i, NULL, &ils_thread_worker, thread_args);
	}
	
	//End threads
	for(int i = 0; i < threads; i++){
		pthread_join( *(thread_id+i), NULL);
	}
	
	//Puts final answer into rvec (in case it is in x0 due to pointer swapping)
	if(iteration > 0 && iteration % 2 == 0){
		for(int i = 0; i < n; i++){
			rvec[i] = x0[i];
		}
	}


	pthread_barrier_destroy(&barrier);
	free(rowsPerThread);
	free(thread_id);
	free(x0);
	free(partialSums);

	//Print out correct number of floating point operations (O(N) = 2*I*N^2)
		std::cout << "Total Mega-FLOP: " << (2.0 * (double)iteration * (double)n * (double)n) / 1.0e6 << std::endl;


	//Redo with direct linear solver if we hit maximum iteration count without converging 
	int iteration_max = std::fmax(2000, n/3);
	if(iteration >= iteration_max && convergence == 0 ){
		printf(" *** ITERATIVE SOLVER FAILED TO REACH CONVERGENCE AFTER  ***\n");
                printf(" *** %d ITERATIONS, SWITCHING TO DIRECT SOLVER ***\n", iteration);
                dls_(num_threads, N, mat, vec, rvec);
	}
}
