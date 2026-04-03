#include <cstring>
#include <stdlib.h>
#include <vector>
#include <thread>
 
extern "C" {

    	double dot_(int* num_threads, int* N, double* vec1, double* vec2);
    	void vvm_(int* num_threads, int* N, double* vec1, double* vec2, double* rmat);
    	void mvv_(int* num_threads, int* N, double* mat,  double* vec,  double* vresult);
    	void mmm_(int* num_threads, int* N, double* mat1, double* mat2, double* rmat);
}

//---C++ Threads DOT CODE---//
double dot_(int* num_threads, int* n, double* vec1, double* vec2){
	int N = *n;
        int threads = *num_threads;
	double sum = 0.0;
	
	//Solve serially if array is small
	if(N < threads){
		for(int i = 0; i < N; i++){
			sum += vec1[i] * vec2[i];
		}
		return sum;
	}

	//Create array of thread and allocate memory for thread management and results
	std::vector<std::thread> thread_worker;
	int *elementsPerThread = (int *) malloc(threads * sizeof(int));
	double *partialSums = (double *) malloc(threads * sizeof(double));
	
	//Determine how to divide elements among threads
	for(int i = 0; i < threads; i++){
		elementsPerThread[i] = N / threads;
	}
	//Accounts for remainders if elements dont equally divide into threads
	for(int i = 0; i < N % threads; i++){
		elementsPerThread[i]++;  
	}
	
	//Begin threads
	int start;
	int end = 0;
	for(int q = 0; q < threads; q++){
		start = end;
		end = start + elementsPerThread[q];

		thread_worker.emplace_back([=](){
			
			double local_sum = 0.0;

			for(int i = start; i < end; i++){
				local_sum += vec1[i] * vec2[i];	
			}

			partialSums[q] = local_sum;
		});	
	}

	//Join threads
	for (auto& thread : thread_worker){
        	thread.join();
    	}
	
	//Add up partial sums to get dot product	
	for(int i = 0; i < threads; i++){
        	sum += partialSums[i];
    	}
	
	free(elementsPerThread);

	thread_worker.clear();

	return sum;
}

//---C++ Threads VVM CODE---//
void vvm_(int* num_threads, int* n, double* a, double* b, double* c){
	int N = *n;
	int threads = *num_threads;

	//Create array of thread and allocate memory for thread management and results
        std::vector<std::thread> thread_worker;
	int * rowsPerThread = (int *) malloc (threads * sizeof(int));

	//Divide rows among threads
	for(int i = 0; i < threads; i++){
		rowsPerThread[i] = N / threads;
	}
	//Accounts for remainder rows when rows dont equally divide into threads
	for(int i = 0; i < N % threads; i++){
		rowsPerThread[i]++;
	}
	
	//Begin threads
	int endRow = 0;
	int startRow;
	for(int i = 0; i < threads; i++){
		startRow = endRow;
		endRow = startRow + rowsPerThread[i];

		thread_worker.emplace_back([=](){
			
			double temp;

			for(int i = startRow; i < endRow; i++){
				temp = a[i];
				for(int j = 0; j < N; j++){
					c[i*N + j] = temp * b[j];
				}
			}		
		});						
	}

	//Join threads
        for (auto& thread : thread_worker){
                thread.join();
        }

	free(rowsPerThread);

	thread_worker.clear();	
}

//---C++ Threads MVV CODE---//
void mvv_(int* num_threads, int* n, double* a,  double* b,  double* c){
	int N = *n;
	int threads = *num_threads;

	//Create array of thread and allocate memory for thread management and results
        std::vector<std::thread> thread_worker;
        int * rowsPerThread = (int *) malloc (threads * sizeof(int));

	//Divide rows among threads
        for(int i = 0; i < threads; i++){
                rowsPerThread[i] = N / threads;
        }
        //Accounts for remainder rows when rows dont equally divide into threads
        for(int i = 0; i < N % threads; i++){
                rowsPerThread[i]++;
        }

	//Begin threads
        int endRow = 0;
        int startRow;
        for(int i = 0; i < threads; i++){
                startRow = endRow;
                endRow = startRow + rowsPerThread[i];

                thread_worker.emplace_back([=](){

                        double temp;

                        for(int i = startRow; i < endRow; i++){
                                temp = 0.0;
                                for(int j = 0; j < N; j++){
                                        temp += a[i*N + j] * b[j];
                                }
				c[i] = temp;
                        }
                });
        }

        //Join threads
        for (auto& thread : thread_worker){
                thread.join();
        }

        free(rowsPerThread);

	thread_worker.clear();
}

//---C++ Threads MMM CODE---//
void mmm_(int* num_threads, int* n, double* a, double* b, double* c){
	int N = *n;
        int threads = *num_threads;

        //Create array of thread and allocate memory for thread management and results
        std::vector<std::thread> thread_worker;
        int * rowsPerThread = (int *) malloc (threads * sizeof(int));

        //Divide rows among threads
        for(int i = 0; i < threads; i++){
                rowsPerThread[i] = N / threads;
        }
        //Accounts for remainder rows when rows dont equally divide into threads
        for(int i = 0; i < N % threads; i++){
                rowsPerThread[i]++;
        }

        //Begin threads
        int endRow = 0;
        int startRow;
        for(int i = 0; i < threads; i++){
                startRow = endRow;
                endRow = startRow + rowsPerThread[i];

                thread_worker.emplace_back([=](){

                        double temp;
			
			for(int i = startRow; i < endRow; i++){
				for(int k = 0; k < N; k++){
					temp = a[i*N + k];
					for(int j = 0; j < N; j++){
						c[i*N + j] += temp * b[j + k*N];
					}		
				}

        		}		

                });
        }

        //Join threads
        for (auto& thread : thread_worker){
                thread.join();
        }

        free(rowsPerThread);

	thread_worker.clear();

}


