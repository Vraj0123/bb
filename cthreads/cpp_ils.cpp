#include <iostream>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <thread>
#include <barrier>
#include <algorithm>
#include <atomic>

extern "C" {
    void ils_(int* threads, int* n, double* a, double* b, double* x);

    // Need the following prototype in case of a zero along the diagonal
    void dls_(int *threads, int* n, double *a, double *b, double *x);
}

// Code to check for zeros along the diagonal
int zerosAlongDiagonal(int N, double *a){
    double ZERO = 0.0;
    for(int i = 0; i < N; i++){
        if(std::fabs(a[i + N*i]) == ZERO){
            return 1;
        }
    }
    return 0;
}

void ils_(int *num_threads, int *n, double *a, double *b, double *x){
    
    int N = *n;
    int threads = *num_threads;
    int iteration = 0;
    int iteration_max = std::fmax(2000, N/3);
    int convergence = 0;
    double const TOL = 5.0e-15;
    
    if(zerosAlongDiagonal(N, a)){
        printf(" *** FOUND A ZERO ELEMENT ALONG MATRIX DIAGONAL ***\n");
        printf(" *** SWITCHING TO DIRECT SOLVER FOR PIVOTING      ***\n");
        dls_(num_threads, n, a, b, x);
        return;
    }
	
    //Initialize x0 and a partial sum array
    double *x0 = (double *) malloc(N * sizeof(double));
    std::vector<double> partialSums(threads, 0.0);

    // Initialize x and x0 and compute maxb serially before starting threads
    double maxb = 0.0;
    for(int i = 0; i < N; i++){
        x[i] = 0.0; 
        x0[i] = b[i];
        if(std::fabs(b[i]) > maxb){
            maxb = std::fabs(b[i]);
        }
    }

    // Create barrier and thread array
    std::barrier sync(threads);
    std::vector<std::thread> thread_worker;

    //Begin threads
    for(int tid = 0; tid < threads; tid++){
        
	// Note x and x0 pointers are captured by value as they are pointers.
        thread_worker.emplace_back([=, &sync, &convergence, &iteration, &partialSums]() {
            
            // Calculate row distribution mathematically instead of looping
            int quotient = N / threads;
            int remainder = N % threads;
            int startRow = tid * quotient + std::min(tid, remainder);
	    int endRow = startRow + quotient;
	    if(tid < remainder){
	    	endRow++;
	    }

            // Create local pointers so threads to swap arrays
            // independently without altering global pointers outside.
            double *localx0 = x0;
            double *localx = x;

            while(convergence == 0 && iteration < iteration_max){
                
                double partialSum = 0.0;

                // Jacobi Reduction Math
                for(int i = startRow; i < endRow; i++){
                    double sum = 0.0;
                    double diag = a[i*N + i];
                    double diag_val = diag * localx0[i];

                    for(int j = 0; j < N; j++){
                        sum += a[i*N + j] * localx0[j];
                    }

                    localx[i] = (b[i] - sum + diag_val) / diag;

                    // Calculate local convergence sums
                    double distance = localx[i] - localx0[i];
                    partialSum += distance * distance;
                }

                // Store partialSum to shared array
                partialSums[tid] = partialSum;

                // Barrier: Wait for all threads to finish computing reduction math
                sync.arrive_and_wait();

                // Only Thread 0 handles convergence check and iteration count update
                if(tid == 0){
                    double totalSum = 0.0;
                    for(int i = 0; i < threads; i++){
                        totalSum += partialSums[i];
                    }
			

		    if(totalSum > 1.0e50){
		    	iteration = iteration_max;
			break;
		    }
		    else if(std::sqrt(totalSum) / maxb < TOL){
                        convergence = 1;
                    }
                	
		    iteration++;
                }

                // Barrier: Wait for Thread 0 to update convergence and iteration count
                sync.arrive_and_wait();

                // Swapping local pointers!
                double *temp = localx0;
                localx0 = localx;
                localx = temp;
            }
        });
    }

    // Join threads back together
    for(auto& thread : thread_worker) {
        thread.join();
    }

    // Because of pointer swapping, we need to check where the final result is 
    // If the iteration count is even, final result is x0
    if(iteration > 0 && iteration % 2 == 0){
        for(int i = 0; i < N; i++){
            x[i] = x0[i];
        }
    }

    free(x0);

    thread_worker.clear();

    //Print out correct number of floating point operations (O(N) = 2*I*N^2)
		std::cout << "Total Mega-FLOP: " << (2.0 * (double)iteration * (double)N * (double)N) / 1.0e6 << std::endl;


    if (convergence == 0) {
        printf(" *** ITERATIVE SOLVER FAILED TO REACH CONVERGENCE AFTER ***\n");
        printf(" *** %d ITERATIONS, SWITCHING TO DIRECT SOLVER ***\n", iteration);
        dls_(num_threads, n, a, b, x);
    }
}
