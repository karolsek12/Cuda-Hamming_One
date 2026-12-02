#pragma once

#include "../global.hpp"
#include <cuda_runtime.h>

#define MAX_THREADS_PER_BLOCK 1024

// proba implementacji Algorytmu2 z dokumentacji wstepnej, teoretycznie dziala poprawnie, ale jest piekielnie wolna
// prosze ignorowac, "proof of concept"


struct GPUExtra{

    int *i_up;
    int *i_down;
    int *flag;
    int *rev_flag;
    int *neg_flag;
    Codes codes;
    Codes codes_copy;

};

typedef struct GPUExtra GPUExtra;

__global__ void CheckNeighbour(Codes code);

__global__ void TransposeCode(Codes codes,int bit);

__global__ void PrepareData(GPUExtra extra, int bit,bool use_copy);

__global__ void Permute(GPUExtra extra,bool use_copy);

void RadixSortGPU(GPUExtra extra,int threads_per_block, int blocks);

void Split(GPUExtra extra,int bit_num,bool use_copy,int threads_per_block, int blocks);

void SolveExtra(Codes* codes);

void FindPairsExtra(GPUExtra extra,int threads_per_block, int blocks);