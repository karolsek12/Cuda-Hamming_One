#pragma once

#include "../global.hpp"

struct CPUTrie{ //struktura drzewa trie, bardzo primitywna, niezbyt dobra dla gpu
	struct CPUTrie *next[2];
    long id; //id wierzcholka odpowiadajacemu kodowi z Codes, tylko liscie maja id, reszta wierzcholkow ma wartosc -1
};

typedef struct CPUTrie CPUTrie;

CPUTrie* CreateTrieCPU(Codes* codes,long* node_count);

void FindPairsCPU(Codes* codes,CPUTrie* trie,bool log_pairs);

void SolveCPU(Codes* codes, CPUTrie* trie,bool log_pairs);

CPUTrie* MallocNode(long* node_count);

void FreeTrie(CPUTrie* trie);

void WipePairs(Codes* codes);
