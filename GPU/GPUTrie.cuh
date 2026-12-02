#pragma once

#include "../global.hpp"
#include "../CPU/CPUTrie.hpp"
#include <cuda_runtime.h>

#define MAX_THREADS_PER_BLOCK 1024


struct GPUTrie{ //struktura drzewa trie, zoptymalizowana pod algorytm na gpu
	long* next; //id lisci danego wierzcholka drzewa, pierwsza polowa to id lisci '0', druga polowa to id lisci '1'
    long* id; //id wierzcholka na i-tej pozycji
    long node_count; //calkowita ilosc wierzcholkow w drzewie
};

typedef struct GPUTrie GPUTrie;

GPUTrie* CreateTrieGPU(CPUTrie* trie,long node_count);

void FreeTrie(GPUTrie* trie);

template <bool log_pairs>
__global__ void FindPairsGPU(Codes codes, GPUTrie trie);

void SolveGPU(Codes* codes, GPUTrie* trie, bool log_pairs);