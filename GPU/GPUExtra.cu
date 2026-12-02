#include "GPUExtra.cuh"
#include <stdio.h>
#include <stdlib.h>
#include <cuda.h>
#include "../Verbose/verbose.hpp"
#include <thrust/execution_policy.h>

// proba implementacji Algorytmu2 z dokumentacji wstepnej, teoretycznie dziala poprawnie, ale jest piekielnie wolna
// prosze ignorowac, "proof of concept"


__global__ void CheckNeighbour(Codes codes){

    long tid = blockIdx.x * blockDim.x + threadIdx.x;
    long n = codes.n;
    long l = codes.l;
    unsigned long long mask = (long long unsigned)1 << (SEGMENT_SIZE -1);

    if(tid >=n-1)
        return;

    mask >>= (codes.remainder-1);
    
    if((mask & codes.code[n*(l-1) + tid]) == (mask & codes.code[n*(l-1) + tid+1] ))
        return;

    for(int i = 0;i<l-1;i++){
        if(codes.code[n*i + tid] != codes.code[n*i + tid+1])
            return;    
    }

    mask = ((~(unsigned long long)0) << (SEGMENT_SIZE - codes.remainder + 1));

    if((mask & codes.code[n*(l-1) + tid]) != (mask & codes.code[n*(l-1) + tid+1] ))
        return;

    codes.pair_count[tid]++;

}

__global__ void TransposeCode(Codes codes,int bit){

    long tid = blockIdx.x * blockDim.x + threadIdx.x;
    long n = codes.n;
    long l = codes.l;
    unsigned long long num;
    unsigned long long bit_to_take;
    unsigned long long carry;
    unsigned long long changed;
    unsigned long long before;
    unsigned long long after;

    if(bit == 0)
        return;

    if(tid>=n)
        return;

    bit += SEGMENT_SIZE - codes.remainder;
    int segment_num = l - 1 - bit /SEGMENT_SIZE;
    int inner_bit = bit % SEGMENT_SIZE;

    bit_to_take = (((unsigned long long)1 << inner_bit)& codes.code[n*segment_num + tid]);
    bit_to_take >>= inner_bit;


    for(int i = segment_num;i<l;i++){
        num = codes.code[n*i + tid];
        if(i < l -1){
            carry = codes.code[n*(i+1) + tid] & ((unsigned long long)1 << (SEGMENT_SIZE -1));
            carry >>= (SEGMENT_SIZE -1 );
        }else{
            carry = bit_to_take;
        }

        if(i == l-1)
            carry <<= (SEGMENT_SIZE - codes.remainder);

        if(i == segment_num){
            before = num & ~((~(unsigned long long)0) >> (SEGMENT_SIZE -1-inner_bit));
            after = num & ~((~(unsigned long long)0) << inner_bit);
            after <<= 1;
            changed = before | after | carry;
        }else{
            changed = (num << 1);
            changed |= carry;
        }

        codes.code[n*i + tid] = changed;
    }



}

__global__ void PrepareData(GPUExtra extra, int bit,bool use_copy){

    long tid = blockIdx.x * blockDim.x + threadIdx.x;
    long n = extra.codes.n;
    long l = extra.codes.l;
    unsigned long long num;
    unsigned long long mask = 1;
    unsigned long long bit_to_take;


    if(tid>=n)
        return;

    bit += SEGMENT_SIZE - extra.codes.remainder;

    int segment_num = bit /SEGMENT_SIZE;
    int inner_bit = bit - segment_num*SEGMENT_SIZE;

    if(use_copy){
        num = extra.codes_copy.code[n*(l-segment_num -1) + tid];
    }else{
        num = extra.codes.code[n*(l-segment_num -1) + tid];
    }
    mask <<= inner_bit;
    bit_to_take = num & mask;
    bit_to_take  >>= inner_bit;

    extra.neg_flag[tid] = 1-bit_to_take;
    extra.rev_flag[n-tid-1] = bit_to_take;
    extra.flag[tid] = bit_to_take;
}

__global__ void Permute(GPUExtra extra,bool use_copy){

    long tid = blockIdx.x * blockDim.x + threadIdx.x;
    long n = extra.codes.n;
    long l = extra.codes.l;
    long index;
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
            num = extra.codes_copy.code[n*j + tid];
            extra.codes.code[n*j + index] = num;
            extra.codes.pair_count[index] = extra.codes_copy.pair_count[tid];

        }else{
            num = extra.codes.code[n*j + tid];
            extra.codes_copy.code[n*j + index] = num;
            extra.codes_copy.pair_count[index] = extra.codes.pair_count[tid];
        }
            
    }
}

void Split(GPUExtra extra, int bit_num,bool use_copy,int threads_per_block, int blocks){

    long n = extra.codes.n;
    PrepareData<<<blocks,threads_per_block>>>(extra,bit_num,use_copy);
    thrust::exclusive_scan(thrust::device,extra.neg_flag,extra.neg_flag + n,extra.i_down);
    thrust::inclusive_scan(thrust::device,extra.rev_flag,extra.rev_flag + n,extra.i_up);
    Permute<<<blocks,threads_per_block>>>(extra,use_copy);
}


void RadixSortGPU(GPUExtra extra,int threads_per_block, int blocks){

    int full = (extra.codes.l-1)*SEGMENT_SIZE + extra.codes.remainder;
    bool use_copy = false;

    for(int i = 0;i<full;i++){
        Split(extra,i,use_copy,threads_per_block, blocks);
        use_copy^=true;
    }
}

void FindPairsExtra(GPUExtra extra,int threads_per_block, int blocks){

    long l = extra.codes.l;
    int full = SEGMENT_SIZE*(l-1) + extra.codes.remainder; 
    Codes temp;

    for(int i = 0;i<full;i++){

        TransposeCode<<<blocks,threads_per_block>>>(extra.codes,i);
        cudaDeviceSynchronize();
        RadixSortGPU(extra,threads_per_block,blocks);
        cudaDeviceSynchronize();
        if(full%2 != 0){
            temp = extra.codes;
            extra.codes = extra.codes_copy;
            extra.codes_copy = temp;
        }

        CheckNeighbour<<<blocks,threads_per_block>>>(extra.codes);
        cudaDeviceSynchronize();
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

    cudaStatus = cudaMalloc(&d_flag, sizeof(int)*n);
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

    cudaStatus = cudaMemcpy(d_code_copy, codes->code , sizeof(long long unsigned)*n*l,cudaMemcpyHostToDevice);
    if (cudaStatus != cudaSuccess)
	{
        fprintf(stderr,"cudaMemcpy error");
		goto ERROR;
	}


    cudaStatus = cudaMemset (d_pair_count, 0, sizeof(long)*n);
    if (cudaStatus != cudaSuccess)
	{
        fprintf(stderr,"cudaMemset error");
		goto ERROR;
	}

    cudaStatus = cudaMemset(d_pair_count_copy, 0, sizeof(long)*n);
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

    FindPairsExtra(extra,threads_per_block,blocks);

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

    if(codes->remainder %2 == 0){
        cudaStatus = cudaMemcpy(codes->pair_count, d_codes.pair_count, sizeof(long)*n,cudaMemcpyDeviceToHost);
        if (cudaStatus != cudaSuccess)
	    {
            fprintf(stderr,"cudaMemcpy error");
		    goto ERROR;
	    }
    }else{
        cudaStatus = cudaMemcpy(codes->pair_count, d_codes_copy.pair_count, sizeof(long)*n,cudaMemcpyDeviceToHost);
        if (cudaStatus != cudaSuccess)
	    {
            fprintf(stderr,"cudaMemcpy error");
		    goto ERROR;
	    }
    }


    for(int i = 0;i<codes->n;i++){
		count += codes->pair_count[i];
	}
    printf("%lld\n",count);

    ERROR:
    printf("to do\n");
}