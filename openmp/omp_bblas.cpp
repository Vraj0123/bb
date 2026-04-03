#include <cstring>
#include <omp.h>


extern "C" {

        double dot_(int* num_threads, int* N, double* vec1, double* vec2);
        void vvm_(int* num_threads, int* N, double* vec1, double* vec2, double* rmat);
        void mvv_(int* num_threads, int* N, double* mat,  double* vec,  double* vresult);
        void mmm_(int* num_threads, int* N, double* mat1, double* mat2, double* rmat);

}


double dot_(int* num_threads, int* N, double* vec1, double* vec2){
        int n = *N;
        double sum = 0.0;

	omp_set_num_threads(*num_threads);

	#pragma omp parallel for reduction(+: sum)
        for(int i = 0; i < n; i++){
                sum += vec1[i] * vec2[i];
        }

        return sum;
}


void vvm_(int* num_threads, int* N, double* vec1, double* vec2, double* rmat){
        int n = *N;
	
	omp_set_num_threads(*num_threads);

	#pragma omp parallel for
        for(int i = 0; i < n; i++){
                double c = vec1[i];
                for(int j = 0; j < n; j++){
                        rmat[i*n + j] = vec2[j] * c;
                }
        }
}

void mvv_(int* num_threads, int* N, double* mat,  double* vec,  double* vresult){
        int n = *N;

	omp_set_num_threads(*num_threads);

	#pragma omp parallel for
        for(int i = 0; i < n; i++){
                double c = 0.0;
                for(int j = 0; j < n; j++){
                        c += mat[i*n + j] * vec[j];
                }
                vresult[i] = c;
        }
}

void mmm_(int* num_threads, int* N, double* mat1, double* mat2, double* rmat){
        int n = *N;

        std::memset(rmat, 0, n*n*sizeof(double));

	omp_set_num_threads(*num_threads);

	#pragma omp parallel for	
        for(int i = 0; i < n; i++){
                for(int k = 0; k < n; k++){
                        double c = mat1[i*n + k];
                        for(int j = 0; j < n; j++){
                                rmat[i*n + j] +=  mat2[j + k*n] * c ;
                        }
                }
        }
}
