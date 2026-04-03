/**********************************************************************
 *
 * DIRECT LINEAR SOLVER (Pthreads Implementation)
 *
 * Based on original serial code by Andrew J. Pounds, Ph.D.
 *
 * ----CREATED USING GOOGLE GEMINI 3----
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
#include <pthread.h>

/* Function prototype for code used in dls */
int strictlyDiagonallyDominant( int N, double *a ); 

/* Struct to pass arguments to threads */
typedef struct {
    int tid;
    int num_threads;
    int N;
    double *a;
    int *p;
    pthread_barrier_t *barrier;
} ThreadArgs;

/* Thread worker for Gaussian Elimination with Partial Pivoting */
void* gep_worker(void* arg) {
    ThreadArgs* args = (ThreadArgs*)arg;
    int tid = args->tid;
    int num_threads = args->num_threads;
    int N = args->N;
    double* a = args->a;
    int* p = args->p;
    pthread_barrier_t* barrier = args->barrier;

    for (int k = 0; k < N - 1; k++) {
        // Thread 0 handles the O(N) pivoting operations while others wait
        if (tid == 0) {
            double pivotMax = *(a + k*N + k);
            int iPivot = k; 
            for (int u = k; u < N; u++) {
                if ( fabs(*(a + u*N + k)) > fabs(pivotMax) ) {
                    pivotMax = *(a + u*N + k);
                    iPivot = u;
                }
            }
            
            // Swap rows if needed
            if ( iPivot != k ) {
                int u = iPivot; 
                for (int j = k; j < N; j++) {
                    double tmp = *(a + k*N + j);
                    *(a + k*N + j) = *(a + u*N + j);
                    *(a + u*N + j) = tmp;
                }
            }

            *(p + k) = iPivot;
            
            if ( *(a + k*N + k) == 0.0 ) {
                printf( "Element a[%d][%d} = %f\n", k, k, *(a+k*N+k)); 
                printf( " *** MATRIX A IS SINGULAR *** \n");
                printf( "    -- EXECUTION HALTED --\n");
                exit(1);
            }
        }

        // Wait for thread 0 to finish pivoting
        pthread_barrier_wait(barrier);

        // Parallel block reduction using cyclic row distribution
        for (int rows = k + 1 + tid; rows < N; rows += num_threads) { 
            *(a + rows*N + k) = *(a + rows*N + k) / *(a + k*N + k);

            for (int rows2 = k + 1; rows2 < N; rows2++) { 
                *(a + rows*N + rows2) = *(a + rows*N + rows2) - 
                    *(a + rows*N + k) * *(a + k*N + rows2) ;
            }
        }

        // Wait for all threads to finish reduction before moving to next k
        pthread_barrier_wait(barrier);
    }
    return NULL;
}

/* Thread worker for LU Factorization */
void* lu_worker(void* arg) {
    ThreadArgs* args = (ThreadArgs*)arg;
    int tid = args->tid;
    int num_threads = args->num_threads;
    int N = args->N;
    double* a = args->a;
    pthread_barrier_t* barrier = args->barrier;

    for (int k = 0; k < N - 1; k++) {
        // Parallel block reduction using cyclic row distribution
        for (int rows = k + 1 + tid; rows < N; rows += num_threads) {
            *(a + rows*N + k) = *(a + rows*N + k) / *(a + k*N + k);

            for (int rows2 = k + 1; rows2 < N; rows2++) { 
                *(a + rows*N + rows2) = *(a + rows*N + rows2) - 
                    *(a + rows*N + k) * *(a + k*N + rows2) ;
            }
        }
        
        // Synchronize before moving to the next column
        pthread_barrier_wait(barrier);
    }
    return NULL;
}


void dls_( int *threads, int *len,  double *a, double *b, double *x ){

    int i, j, k, N;
    int singular;
    double tmp;
    double ZERO = 0.0;
    int *p;

    N = *len;
    int num_threads = *threads;
    if (num_threads < 1) num_threads = 1;

    // Thread management variables
    pthread_t* thread_handles = (pthread_t*) malloc(num_threads * sizeof(pthread_t));
    ThreadArgs* thread_args = (ThreadArgs*) malloc(num_threads * sizeof(ThreadArgs));
    pthread_barrier_t barrier;

    if ( ! strictlyDiagonallyDominant( N, a ) ) {

        p = (int*) malloc( (N-1) * sizeof(int) );
        for (k=0;k<N-1;k++) *(p+k)=k;

        // Initialize barrier and create threads for GEP
        pthread_barrier_init(&barrier, NULL, num_threads);
        for (int t = 0; t < num_threads; t++) {
            thread_args[t].tid = t;
            thread_args[t].num_threads = num_threads;
            thread_args[t].N = N;
            thread_args[t].a = a;
            thread_args[t].p = p;
            thread_args[t].barrier = &barrier;
            pthread_create(&thread_handles[t], NULL, gep_worker, &thread_args[t]);
        }

        // Wait for workers to finish the O(N^3) portion
        for (int t = 0; t < num_threads; t++) {
            pthread_join(thread_handles[t], NULL);
        }
        pthread_barrier_destroy(&barrier);

        // Perform O(N^2) back substitution serially
        for (k=0; k<N-1; k++ ) {
            tmp = *(b+k);
            *(b+k) = *(b+ *(p+k));
            *(b+ *(p+k)) = tmp;

            for (j=k+1;j<N;j++) 
                *(b+j)= *(b+j) - *(b+k) * *(a+N*j+k);  
        } 

        *(b+N-1) = *(b+N-1) / *(a+N*(N-1)+(N-1));
        for (i=N-2;i>=0;i--){
            tmp = 0.0;
            for (j=i+1;j<N;j++) {
                tmp = tmp + *(a+i*N+j) * *(b+j);
            }
            *(b+i) = ( *(b+i) - tmp ) / *(a+i*N+i); 
        }

        for (i=0;i<N;i++) *(x+i) = *(b+i);

        free(p);
    }
    else {

        singular = 1; 
        i=0;
        while ( i<N  && singular ) {
            singular = *(a+i*N+i) == ZERO;   
            i++;
        }

        if ( singular ) {
            printf( " *** MATRIX A IS SINGULAR *** \n");
            printf( "    -- EXECUTION HALTED -- \n");
            exit(1);
        }

        // Initialize barrier and create threads for LU Decomposition
        pthread_barrier_init(&barrier, NULL, num_threads);
        for (int t = 0; t < num_threads; t++) {
            thread_args[t].tid = t;
            thread_args[t].num_threads = num_threads;
            thread_args[t].N = N;
            thread_args[t].a = a;
            thread_args[t].p = NULL; 
            thread_args[t].barrier = &barrier;
            pthread_create(&thread_handles[t], NULL, lu_worker, &thread_args[t]);
        }

        // Wait for workers to finish LU Factorization
        for (int t = 0; t < num_threads; t++) {
            pthread_join(thread_handles[t], NULL);
        }
        pthread_barrier_destroy(&barrier);

        // Perform O(N^2) substitution serially
        for (k=0; k<N-1; k++ ) {
            for (j=k+1;j<N;j++) 
                *(b+j)= *(b+j) - *(b+k) * *(a+N*j+k);  
        } 

        *(b+N-1) = *(b+N-1) / *(a+N*(N-1)+(N-1));
        for (i=N-2;i>=0;i--){
            tmp = 0.0;
            for (j=i+1;j<N;j++) {
                tmp = tmp + *(a+i*N+j) * *(b+j);
            }
            *(b+i) = ( *(b+i) - tmp ) / *(a+i*N+i); 
        }

        for (i=0;i<N;i++) *(x+i) = *(b+i);
    }

    // Cleanup thread structures
    free(thread_handles);
    free(thread_args);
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
