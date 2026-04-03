#include <cstring>

 
extern "C" {

    	double dot_(int* num_threads, int* N, double* vec1, double* vec2);
    	void vvm_(int* num_threads, int* N, double* vec1, double* vec2, double* rmat);
    	void mvv_(int* num_threads, int* N, double* mat,  double* vec,  double* vresult);
    	void mmm_(int* num_threads, int* N, double* mat1, double* mat2, double* rmat);
    	void dls_(int* num_threads, int* N, double* mat,  double* vec,  double* rvec);
    	void ils_(int* num_threads, int* N, double* mat,  double* vec,  double* rvec); 

}


double dot_(int* num_threads, int* N, double* vec1, double* vec2){
	int n = *N; 
	double sum = 0.0;

	for(int i = 0; i < n; i++){
		sum += vec1[i] * vec2[i];
	}

	return sum;
}


void vvm_(int* num_threads, int* N, double* vec1, double* vec2, double* rmat){
	int n = *N;
	double c;
	
	for(int i = 0; i < n; i++){
		c = vec1[i];
		for(int j = 0; j < n; j++){
			rmat[i*n + j] = vec2[j] * c;
		}
	}
}

void mvv_(int* num_threads, int* N, double* mat,  double* vec,  double* vresult){
	int n = *N;
	double c;
	
	for(int i = 0; i < n; i++){
		c = 0.0;	
		for(int j = 0; j < n; j++){
			c += mat[i*n + j] * vec[j];
		}
		vresult[i] = c;
	}
}

void mmm_(int* num_threads, int* N, double* mat1, double* mat2, double* rmat){
	int n = *N;
	double c;
        
	std::memset(rmat, 0, n*n*sizeof(double));

	for(int i = 0; i < n; i++){
		for(int k = 0; k < n; k++){
			c = mat1[i*n + k];
			for(int j = 0; j < n; j++){
				rmat[i*n + j] +=  mat2[j + k*n] * c ;
			}
		}
	}
}


