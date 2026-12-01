#pragma once

#include "../global.hpp"

struct CPUTrie{
	struct CPUTrie *next[2];
    long id;   
};

typedef struct CPUTrie CPUTrie;

CPUTrie* CreateTrieCPU(Codes* codes,long* node_count);

void FindPairsCPU(Codes* codes,CPUTrie* trie,bool log_pairs);

void SolveCPU(Codes* codes, CPUTrie* trie,bool log_pairs);

CPUTrie* MallocNode(long* node_count);

void FreeTrie(CPUTrie* trie);

void WipePairs(Codes* codes);
