
/**********************************************************************
 *	
 * DIRECT LINEAR SOLVER (MODIFIED TO USE C++ Threads)
 *
 * Andrew J. Pounds, Ph.D.
 * Spring 2018
 *
 * Unless otherwise noted, all code and methods belong to the author.
 * Equations for Gaussian Elimnation with Partial Pivoting and the the
 * LU Decomposition we adapted from Golub and van Loan,
 * "Matrix Computations", Johns Hopkins University press, 1996.
 *
 **********************************************************************/

#ifdef __cplusplus
extern "C" {
#endif
    void dls_( int *threads, int *len,  double *a, double *b, double*c );
#ifdef __cplusplus
}
#endif

#include <math.h>  
#include <stdio.h>  
#include <stdlib.h>
#include <vector>
#include <thread>
#include <barrier>
#include <atomic>
#include <algorithm>

/* Function prototype for code used in dls */
int strictlyDiagonallyDominant( int N, double *a ); 

void dls_( int *num_threads, int *len,  double *a, double *b, double *x ){

    /* in serial code, *threads not used. It is retained here so the code can be called
     * identically to the threaded methods.
     */
    
    int N = *len;
    int threads = *num_threads;
    double ZERO = 0.0;
    int singular = 0.0;
    int *p;

    // Check A for strict diagonal dominance to see if we can reduce the matrix without 
    // doing any row interchanges.   We could also check for positive definiteness to
    // achieve the same thing.

    if ( ! strictlyDiagonallyDominant( N, a ) ) {

        // Do Gaussian Elimination with Partial Pivoting 
        //   (modified from Golub and van Load, Chapter 3) 

        // Create an array to hold pivot swaps 

        p = (int *) malloc( (N-1) * sizeof(int) );
        for (int k=0;k<N-1;k++) p[k] = k;

	
	//Create barrier and initialize thread array
	std::barrier sync(threads);
	std::vector<std::thread> thread_worker;

	//Begin threads for partial pivoting
	for(int tid = 0; tid < threads; tid++){
		
		thread_worker.emplace_back([=, &sync, &singular]() {
			
			int iPivot, rows, rows2, u;
    			double pivotMax, tmp;

			// Search for largest value in the column and swap the 
        		// entire row containing that value with the current
        		// pivot row.

			for (int k = 0; k < N - 1; k++) {
				
				//Have Thread 0 handle the pivoting serially
				//As this is O(N) the overhead from parallelizing this not worth it
				if(tid == 0){
					pivotMax = a[k*N+k];
                        		iPivot = k; 
                        		for (u = k; u < N; u++) {
                            			if (std::fabs(a[u*N+k]) > std::fabs(pivotMax)) {
                                			pivotMax = a[u*N+k];
                                			iPivot = u;
                            			}				
					}
					
					// If a greater pivot value was found, swap the rows.
					if (iPivot != k) {
                            			u = iPivot; 
                            			for (int j = 0; j < N; j++) {
                                			tmp = a[k*N+j];
                                			a[k*N+j] = a[u*N+j];
                                			a[u*N+j] = tmp;
                            			}

						double tmp_b = b[k];
                                        	b[k] = b[u];
                                        	b[u] = tmp_b;
                        		}
					
					p[k] = iPivot;
                        		if (a[k*N+k] == ZERO){
						singular = 1;
					}

				}

				// Barrier: Wait for Thread 0 to finish pivoting before continuing
				sync.arrive_and_wait();
				
				if(singular){
					break;
				}

				//Block Reduction
				int rowsLeft = N - (k + 1);
				if(rowsLeft > 0){

					//Determine which rows each thread iterates over
                                        int quotient = rowsLeft / threads;
                                        int remainder = rowsLeft % threads;
                                        int startRow = (k + 1) + (tid * quotient) + std::min(tid, remainder);                         
                                        int endRow  = startRow + quotient;
                                        if( tid < remainder){
                                                endRow ++;
                                        }

					//Actual block reduction computation
					for(rows = startRow; rows < endRow; rows++){
						a[rows*N+k] = a[rows*N+k] / a[k*N+k];
						for(rows2 = k + 1; rows2 < N; rows2++){
							a[rows*N+rows2] -= a[rows*N+k] * a[k*N+rows2];
						}	
					}
				}

				// Barrier: Wait for threads to finish block reduction code before next 'k'
				sync.arrive_and_wait();
			}		
		});

	}

	//Join threads back together
	for(auto& thread : thread_worker) {
            thread.join();
        }

	thread_worker.clear();

	if(singular){
		printf( " *** MATRIX A IS SINGULAR *** \n");
            	printf( "    -- EXECUTION HALTED -- \n");
            	exit(1);
	}

	// At this point the LU factorizaton should be done and we have to do two
        // triangular back substitutions.  The solution to Ax=b is solved by first
        // solving Ly=b for y and then Ux=y for the solution vector x.

        // Solving lower-triangular (Ly=b) first, overwriting b with y

	
        for (int k=0; k<N-1; k++ ) {
            for (int j=k+1;j<N;j++)
                b[j] = b[j] - b[k] * a[N*j+k];  
        } 

        // Now we can do the backward substitution to get the solution
        // vector x for the upper-triangular system (Ux=y) overwriting y (stored in b)
        // with x

        b[N-1] = b[N-1] / a[N*(N-1)+(N-1)];
        for (int i=N-2;i>=0;i--){
            double tmp = 0.0;
            for (int j=i+1;j<N;j++) {
                tmp += a[i*N+j] * b[j];
            }
            b[i] = ( b[i] - tmp ) / a[i*N+i]; 
        }

        for (int i=0;i<N;i++) x[i] = b[i];
	free(p);

        // At this point the solution to the system should be in vector x 

    }

    else{

    	// Since we know the matrix is strictly diagonally dominant, verify
        // that none of the pivot elements are equal to zero
	
	singular = 1; 
        int i = 0;
        while ( i<N && singular ) {
            singular = (a[i*N+i] == ZERO);   
            i++;
        }

	if ( singular ) {
            printf( " *** MATRIX A IS SINGULAR *** \n");
            printf( "    -- EXECUTION HALTED -- \n");
            exit(1);
        }

        //Create barrier and initialize thread array
	std::barrier sync(threads);
        std::vector<std::thread> thread_worker;

	for(int tid = 0; tid < threads; tid++){
            
            	thread_worker.emplace_back([=, &sync]() {

			int iPivot, rows, rows2, u;
    			double pivotMax, tmp;
			 
			// We know at this point that we have a strictly diagonally dominant matrix that is
        		// not singular -- so it sould be possible to do the LU factorization.
        		//   (modified from Golub and van Loan, Chapter 3)

			for (int k = 0; k < N - 1; k++) {

				//Block Reduction
                                int rowsLeft = N - (k + 1);
                                if(rowsLeft > 0){

                                        //Determine which rows each thread iterates over
                                        int quotient = rowsLeft / threads;
                                        int remainder = rowsLeft % threads;
                                        int startRow = (k + 1) + (tid * quotient) + std::min(tid, remainder);
                                        int endRow  = startRow + quotient;
                                        if( tid < remainder){
                                                endRow++;
                                        }

                                        //Actual block reduction computation
                                        for(rows = startRow; rows < endRow; rows++){
                                                a[rows*N+k] = a[rows*N+k] / a[k*N+k];
                                                for(rows2 = k + 1; rows2 < N; rows2++){
                                                        a[rows*N+rows2] -= a[rows*N+k] * a[k*N+rows2];
                                                }
                                        }
                                }

				// Barrier: Wait for threads to finish block reduction code before next 'k'
                                sync.arrive_and_wait();
			}
		});
    	}

    	//Join threads back together
    	for(auto& thread : thread_worker) {
    	thread.join();
    	}
	
	thread_worker.clear();

	// At this point the LU factorizaton should be done and we have to do two
        // triangular back substitutions.  The solution to Ax=b is solved by first
        // solving Ly=b for y and then Ux=y for the solution vector x.

        // Solving lower-triangular (Ly=b) first, overwriting b with y

        for (int k=0; k<N-1; k++ ) {
            for (int j=k+1;j<N;j++)
                b[j] = b[j] - b[k] * a[N*j+k];
        }

        // Now we can do the backward substitution to get the solution
        // vector x for the upper-triangular system (Ux=y) overwriting y (stored in b)
        // with x

        b[N-1] = b[N-1] / a[N*(N-1)+(N-1)];
        for (int i=N-2;i>=0;i--){
            double tmp = 0.0;
            for (int j=i+1;j<N;j++) {
                tmp += a[i*N+j] * b[j];
            }
            b[i] = ( b[i] - tmp ) / a[i*N+i];
        }

        for (int i=0;i<N;i++) x[i] = b[i];

        // At this point the solution to the system should be in vector x
}

}

int strictlyDiagonallyDominant( int N, double *a ) {

    double sum;
    int i, testPassed, row;

    testPassed = 1;
    row = 0;
    sum = 0.0;
    for (row=0;row<N;row++) { 
        if (testPassed) {
            sum = 0.0;
            for (i=0;i<N;i++) sum+=*(a+row*N+i);
            sum-=fabs(*(a+row*N+row)); 
            testPassed = fabs(*(a+row*N+row)) > sum;
        }
    }

    return testPassed;
}



