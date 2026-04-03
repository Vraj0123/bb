#include <cstring>
#include <stdio.h>
#include <stdlib.h>
#include <pthread.h>


extern "C" {

    	double dot_(int* num_threads, int* N, double* vec1, double* vec2);
    	void vvm_(int* num_threads, int* N, double* vec1, double* vec2, double* rmat);
    	void mvv_(int* num_threads, int* N, double* mat,  double* vec,  double* vresult);
    	void mmm_(int* num_threads, int* N, double* mat1, double* mat2, double* rmat);
    	void dls_(int* num_threads, int* N, double* mat,  double* vec,  double* rvec);
    	void ils_(int* num_threads, int* N, double* mat,  double* vec,  double* rvec); 

}

//---PTHREADS DOT CODE---//

//Struct to pass arguments to threads for dot
struct dot_args{
	int start;
	int end;
	double *a;
	double *b;
	double *partialSum;
};

//Process running on each thread
void *dot_thread_worker(void *arg){

        struct dot_args *thread_args = (struct dot_args *) arg;

        int start, end;
        double *a, *b;

        start = thread_args -> start;
        end = thread_args -> end;
        a = thread_args -> a;
        b = thread_args -> b;

        double sum = 0.0;

        for(int i = start; i < end; i++){
                sum += a[i] * b[i];
        }

        *(thread_args -> partialSum) = sum;

        free(thread_args);
        pthread_exit(NULL);
}

double dot_(int* num_threads, int* N, double* vec1, double* vec2){
	int n = *N;
	int threads = *num_threads;
	
	double sum = 0.0;
	
	//Solve serially if array is small
	if( n < threads){
		for(int i = 0; i < n; i++){
			sum += vec1[i] * vec2[i];
		}
		return sum;
	}

	//Allocate memory for thread management and results
	pthread_t *thread_id = (pthread_t *) malloc(threads * sizeof(pthread_t));
	int *elementsPerThread = (int *) malloc(threads * sizeof(int));
	double *partialSums = (double *) malloc(threads * sizeof(double));

	//Determine how to divide elements among threads
	for(int i = 0; i < threads; i++){
		elementsPerThread[i] = n / threads;
	}
	//Accounts for remainders if elements dont equally divide into threads
	for(int i = 0; i < n % threads; i++){
		elementsPerThread[i]++;  
	}

	//Construct the structs start the threads
	int end = 0;
	int start;
	for(int i = 0; i < threads; i++){
		start = end;
		end  = start + elementsPerThread[i];

		struct dot_args *thread_args = (struct dot_args *) malloc(sizeof(struct dot_args));
		thread_args -> start = start;
		thread_args -> end = end;
		thread_args -> a = vec1;
		thread_args -> b = vec2;
		thread_args -> partialSum = &partialSums[i];

		pthread_create(thread_id+i, NULL, &dot_thread_worker, thread_args);	
	}

	for(int i = 0; i < threads; i++){
		pthread_join( *(thread_id+i), NULL );
		sum += partialSums[i];
	}

	free(elementsPerThread);
	free(thread_id);
	free(partialSums);

	return sum;
}

//---PTHEADS VVM CODE---//

//Struct to pass arguments to threads for vvm
struct vvm_args{
	int N;
	int startRow;
	int endRow;
	double *a;
	double *b;
	double *c;
};

//Process running on each thread
void *vvm_thread_worker(void *arg){
	
	struct vvm_args *thread_args = (struct vvm_args *) arg;
	
	int N = thread_args -> N;
	int startRow = thread_args -> startRow;
	int endRow = thread_args -> endRow;
	double *a = thread_args -> a;
	double *b = thread_args -> b;
	double *c = thread_args -> c;

	double temp;

	for(int i = startRow; i < endRow; i++ ){
		temp = a[i];
		for(int j = 0; j < N; j++){
			c[i*N + j] = temp * b[j];
		}
	}

	free(thread_args);
	pthread_exit(NULL);	
}

void vvm_(int* num_threads, int* N, double* vec1, double* vec2, double* rmat){
	int n = *N;
	int threads = *num_threads;

	//Allocate memory for thread management
	pthread_t *thread_id = (pthread_t *) malloc(threads * sizeof(pthread_t));
	int * rowsPerThread = (int *) malloc (threads * sizeof(int));

	//Divide rows among threads
	for(int i = 0; i < threads; i++){
		rowsPerThread[i] = n / threads;
	}
	//Accounts for remainder rows when rows dont equally divide into threads
	for(int i = 0; i < n % threads; i++){
		rowsPerThread[i]++;
	}
	
	//Construct the argument structs and start the threads
	int endRow = 0;
	int startRow;
	for(int i = 0; i < threads; i++){
		startRow = endRow;
		endRow = startRow + rowsPerThread[i];

		struct vvm_args *thread_args = (struct vvm_args *) malloc(sizeof(struct vvm_args));
		thread_args -> N = n;
		thread_args -> startRow = startRow;
		thread_args -> endRow = endRow;
		thread_args -> a = vec1;
		thread_args -> b = vec2;
		thread_args -> c = rmat;
		
		pthread_create(thread_id+i, NULL, &vvm_thread_worker, thread_args);
	}

	for(int i = 0; i < threads; i++){
		pthread_join( *(thread_id+i), NULL);
	}

	free(rowsPerThread);
	free(thread_id);
}

//---PTHREADS MVV CODE---//

//Struct to pass arguments to threads for mvv
struct mvv_args{
        int N;
        int startRow;
        int endRow;
        double *a;
        double *b;
        double *c;
};

//Process running on each thread
void *mvv_thread_worker(void *arg){

	struct mvv_args *thread_args = (struct mvv_args *) arg;

	int N = thread_args -> N;
        int startRow = thread_args -> startRow;
        int endRow = thread_args -> endRow;
        double *a = thread_args -> a;
        double *b = thread_args -> b;
        double *c = thread_args -> c;

	double temp;

	for(int i = startRow; i < endRow; i++){
		temp = 0.0;
		for(int j = 0; j < N; j++){
			temp += a[i*N + j] * b[j];
		}
		c[i] = temp;
	}

	free(thread_args);
	pthread_exit(NULL);	
}


void mvv_(int* num_threads, int* N, double* mat,  double* vec,  double* vresult){
	int n = *N;
        int threads = *num_threads;

        //Allocate memory for thread management
        pthread_t *thread_id = (pthread_t *) malloc(threads * sizeof(pthread_t));
        int * rowsPerThread = (int *) malloc (threads * sizeof(int));

        //Divide rows among threads
        for(int i = 0; i < threads; i++){
                rowsPerThread[i] = n / threads;
        }
        //Accounts for remainder rows when rows dont equally divide into threads
        for(int i = 0; i < n % threads; i++){
                rowsPerThread[i]++;
        }

	//Construct the argument structs and start the threads
        int endRow = 0;
        int startRow;
        for(int i = 0; i < threads; i++){
                startRow = endRow;
                endRow = startRow + rowsPerThread[i];

                struct mvv_args *thread_args = (struct mvv_args *) malloc(sizeof(struct mvv_args));
                thread_args -> N = n;
                thread_args -> startRow = startRow;
                thread_args -> endRow = endRow;
                thread_args -> a = mat;
                thread_args -> b = vec;
                thread_args -> c = vresult;

                pthread_create(thread_id+i, NULL, &mvv_thread_worker, thread_args);
        }
	
	//End threads
        for(int i = 0; i < threads; i++){
                pthread_join( *(thread_id+i), NULL);
        }

        free(rowsPerThread);
        free(thread_id);
}

//---PTHREADS MMM CODE---//

//Struct to pass arguments to threads for mmm
struct mmm_args{
        int N;
        int startRow;
        int endRow;
        double *a;
        double *b;
        double *c;
};

//Process running on each thread
void *mmm_thread_worker(void *arg){

        struct mmm_args *thread_args = (struct mmm_args *) arg;

        int N = thread_args -> N;
        int startRow = thread_args -> startRow;
        int endRow = thread_args -> endRow;
        double *a = thread_args -> a;
        double *b = thread_args -> b;
        double *c = thread_args -> c;

        double temp;

        for(int i = startRow; i < endRow; i++){
		for(int k = 0; k < N; k++){
			temp = a[i*N + k];
			for(int j = 0; j < N; j++){
				c[i*N + j] += temp * b[j + k*N];
			}	
		}

        }

        free(thread_args);
        pthread_exit(NULL);
}

void mmm_(int* num_threads, int* N, double* mat1, double* mat2, double* rmat){
	int n = *N;
        int threads = *num_threads;

        //Allocate memory for thread management
        pthread_t *thread_id = (pthread_t *) malloc(threads * sizeof(pthread_t));
        int * rowsPerThread = (int *) malloc (threads * sizeof(int));

        //Divide rows among threads
        for(int i = 0; i < threads; i++){
                rowsPerThread[i] = n / threads;
        }
        //Accounts for remainder rows when rows dont equally divide into threads
        for(int i = 0; i < n % threads; i++){
                rowsPerThread[i]++;
        }

	//Zero result matrix prior to intializing threads
	std::memset(rmat, 0, n * n * sizeof(double));

	//Construct the argument structs and start the threads
        int endRow = 0;
        int startRow;
        for(int i = 0; i < threads; i++){
                startRow = endRow;
                endRow = startRow + rowsPerThread[i];

		struct mmm_args *thread_args = (struct mmm_args *) malloc(sizeof(struct mmm_args));
                thread_args -> N = n;
                thread_args -> startRow = startRow;
                thread_args -> endRow = endRow;
                thread_args -> a = mat1;
                thread_args -> b = mat2;
                thread_args -> c = rmat;

                pthread_create(thread_id+i, NULL, &mmm_thread_worker, thread_args);
        }

	//End threads
        for(int i = 0; i < threads; i++){
                pthread_join( *(thread_id+i), NULL);
        }

        free(rowsPerThread);
        free(thread_id);
}


