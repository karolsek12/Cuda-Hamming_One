#include "GPUTrie.cuh"
#include <stdio.h>
#include <stdlib.h>
#include <cuda.h>
#include "../Verbose/verbose.hpp"
#include <thrust/execution_policy.h>





__global__ void PrepareData(GPUExtra extra, int bit,bool use_copy){

    long tid = blockIdx.x * blockDim.x + threadIdx.x;
    long n = extra.codes->n;
    long l = extra.codes->l;
    unsigned long long num;
    unsigned long long mask = 1;
    unsigned long long bit;


    if(tid>=n)
        return;

    int segment_num = bit /SEGMENT_SIZE;
    int inner_bit = bit - segment_num*SEGMENT_SIZE 

    if(use_copy){
        num = extra.codes_copy[n*(l-segment_num -1) + tid];
    }else{
        num = extra.codes[n*(l-segment_num -1) + tid];
    }
    mask <<= inner_bit;
    bit = num&mask;
    bit >>= inner_bit;

    extra.neg_flag[tid] = 1-bit;
    extra.rev_flag[n-tid-1] = bit;
    extra.flag[tid] = bit;
}

__global__ void Permute(GPUExtra extra,bool use_copy){

    long tid = blockIdx.x * blockDim.x + threadIdx.x;
    long n = extra.codes->n;
    long l = extra.codes->l;
    long index;
    long unsigned r = extra.codes->remainder;
    long unsigned bound = SEGMENT_SIZE;
    long long unsigned num;

    if(tid>=n)
        return;

    if(extra.flag[tid]){
        index = n - extra.i_up[n-tid-1];
    }else{
        index = extra.i_down[tid];
    }


    for(int j = 0;j<l;j++){

        if(use_copy){
            num = extra.codes_copy->code[n*j + tid];
            extra.codes->code[n*j + index] = num;
            extra.codes->pair_count[index] = extra.codes_copy->pair_count[tid];

        }else{
            num = extra.codes->code[n*j + tid];
            extra.codes_copy->code[n*j + index] = num;
            extra.codes_copy->pair_count[index] = extra.codes->pair_count[tid];
        }
            
    }
}


void Split(GPUExtra extra, int bit_num,bool use_copy,int threads_per_block, int blocks){
    long n = extra.codes->n;
    PrepareData<<<blocks,threads_per_block>>>(extra,bit_num,use_copy);
    thrust::exclusive_scan(thrust::device,extra.neg_flag,extra.neg_flag + n,extra.i_down);
    thrust::inclusive_scan(thrust::device,extra.rev_flag,extra.rev_flag + n,extra.i_up);
    Permute<<<blocks,threads_per_block>>>(extra,use_copy);
}


void RadixSortGPU(GPUExtra extra,int threads_per_block, int blocks){

    int full = (extra.codes->l-1)*SEGMENT_SIZE + extra.codes->remainder;
    bool use_copy = false;

    for(int i = 0;i<full;i++){
        Split(extra,i, threads_per_block, blocks));
        use_copy^=true;
    }
}


void SolveExtra(Codes* codes){

    long n = codes->n;
    long l = codes->l;
    cudaError_t cudaStatus;

    GPUExtra extra;

    Codes d_codes;
    Codes d_codes_copy;

    long long unsigned* d_code;
	long* d_pair_count;

    long long unsigned* d_code_copy;
	long* d_pair_count_copy;

    int *d_i_up;
    int *d_i_down;
    int *d_flag;
    int *d_rev_flag;
    int *d_neg_flag;

    int threads_per_block;
    int blocks;

    long long count = 0;

    cudaStatus = cudaMalloc(&d_code, sizeof(long long unsigned)*n*l);
	if (cudaStatus != cudaSuccess)
	{
        fprintf(stderr, "cudaMalloc error");
		goto ERROR;
	}

    cudaStatus = cudaMalloc(&d_code_copy, sizeof(long long unsigned)*n*l);
	if (cudaStatus != cudaSuccess)
	{
        fprintf(stderr, "cudaMalloc error");
		goto ERROR;
	}

    cudaStatus = cudaMalloc(&d_pair_count, sizeof(long)*n);
	if (cudaStatus != cudaSuccess)
	{
        fprintf(stderr, "cudaMalloc error");
		goto ERROR;
	}

    cudaStatus = cudaMalloc(&d_pair_count_copy, sizeof(long)*n);
	if (cudaStatus != cudaSuccess)
	{
        fprintf(stderr, "cudaMalloc error");
		goto ERROR;
	}

    cudaStatus = cudaMalloc(&d_i_up, sizeof(int)*n);
	if (cudaStatus != cudaSuccess)
	{
        fprintf(stderr, "cudaMalloc error");
		goto ERROR;
	}

    cudaStatus = cudaMalloc(&d_i_down, sizeof(int)*n);
	if (cudaStatus != cudaSuccess)
	{
        fprintf(stderr, "cudaMalloc error");
		goto ERROR;
	}

    cudaStatus = cudaMalloc(&d_i_flag, sizeof(int)*n);
	if (cudaStatus != cudaSuccess)
	{
        fprintf(stderr, "cudaMalloc error");
		goto ERROR;
	}

    cudaStatus = cudaMalloc(&d_rev_flag, sizeof(int)*n);
	if (cudaStatus != cudaSuccess)
	{
        fprintf(stderr, "cudaMalloc error");
		goto ERROR;
	}

    cudaStatus = cudaMalloc(&d_neg_flag, sizeof(int)*n);
	if (cudaStatus != cudaSuccess)
	{
        fprintf(stderr, "cudaMalloc error");
		goto ERROR;
	}

    cudaStatus = cudaMemcpy(d_code, codes->code , sizeof(long long unsigned)*n*l,cudaMemcpyHostToDevice);
    if (cudaStatus != cudaSuccess)
	{
        fprintf(stderr,"cudaMemcpy error");
		goto ERROR;
	}


    cudaStatus = cudaMemcpy(d_pair_count, codes->pair_count , sizeof(long)*n,cudaMemcpyHostToDevice);
    if (cudaStatus != cudaSuccess)
	{
        fprintf(stderr,"cudaMemcpy error");
		goto ERROR;
	}

    cudaStatus = cudaMemcpy(d_code_copy, codes->code , sizeof(long long unsigned)*n*l,cudaMemcpyHostToDevice);
    if (cudaStatus != cudaSuccess)
	{
        fprintf(stderr,"cudaMemcpy error");
		goto ERROR;
	}


    cudaStatus = cudaMemset (d_pair_count, 0, sizeof(long)*n)
    if (cudaStatus != cudaSuccess)
	{
        fprintf(stderr,"cudaMemset error");
		goto ERROR;
	}

    cudaStatus = cudaMemset(d_pair_count_copy, 0, sizeof(long)*n)
    if (cudaStatus != cudaSuccess)
	{
        fprintf(stderr,"cudaMemset error");
		goto ERROR;
	}


    d_codes.code = d_code;
    d_codes.pair_count = d_pair_count;
    d_codes.n = n;
    d_codes.l = l;
    d_codes.remainder = codes->remainder;

    d_codes_copy.code = d_code_copy;
    d_codes_copy.pair_count = d_pair_count_copy;
    d_codes_copy.n = n;
    d_codes_copy.l = l;
    d_codes_copy.remainder = codes->remainder;

    extra.i_up = d_i_up;
    extra.i_down = d_i_down;
    extra.flag = d_flag;
    extra.rev_flag = d_rev_flag;
    extra.neg_flag = d_neg_flag;
    extra.codes = d_codes;
    extra.codes_copy = d_codes_copy;


    if(n <= MAX_THREADS_PER_BLOCK){
        blocks = 1;
        threads_per_block = n;
    }else{

        threads_per_block = MAX_THREADS_PER_BLOCK;
        if(n%MAX_THREADS_PER_BLOCK == 0){
            blocks = n/MAX_THREADS_PER_BLOCK;
        }else{
            blocks = n/MAX_THREADS_PER_BLOCK +1;
        }
    }

    RadixSortGPU(extra,threads_per_block,blocks);

    cudaStatus= cudaGetLastError();
    if(cudaStatus != cudaSuccess){
        fprintf(stderr, "kernel error");
		goto ERROR;
    }
    cudaStatus = cudaDeviceSynchronize();
	if (cudaStatus != cudaSuccess)
	{
		fprintf(stderr, "cudaSynchronize error");
		goto ERROR;
	}

    for(int i = 0;i<10;i++){
        PrintBinary(d_codes,i);
        printf("\n");
    }
    printf("\n");

    for(int i = 0;i<10;i++){
        PrintBinary(d_codes_copy,i);
        printf("\n");
    }
    printf("\n");


    ERROR:
}

void PrintBinary(Codes* codes, long id){

    long n = codes->n;
    long l = codes->l;
    long r = codes->remainder;
    long unsigned int bound = SEGMENT_SIZE;
    long unsigned int num;
    long unsigned int mask;
    long unsigned int bit;


    for(long i = 0;i<l;i++){

        mask = (long)1 << (SEGMENT_SIZE -1);
        num = codes->code[n*i + id];

        if(i == l-1){
            bound = r;
        }else{
            bound = SEGMENT_SIZE;
        }
        for(long unsigned int k = 0;k<bound;k++){
            bit = num & mask;
            mask >>=1;
            bit >>= (SEGMENT_SIZE -k -1);
            printf("%ld",bit);
        }

    }

}