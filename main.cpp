#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "global.hpp"
#include "InputReading/inputReading.hpp"
#include <time.h>
#include "CPU/CPUTrie.hpp"
#include "GPU/GPUTrie.cuh"
#include "GPU/GPUExtra.cuh"

using namespace std;

void usage()
{
	fprintf(stderr, "USAGE: HammingOne input_file [-c] [-v]\n");
	exit(EXIT_FAILURE);
}


int main(int argc, char* argv[]) {
	
	FILE *file;
	int on_which = NOT_SET;
	int output_type = NOT_SET;
	Codes* codes;
	float start,end;
	long node_count = 0;
	bool log_pairs;

	if (argc < 2 || argc >4)
		usage();

	file = fopen(argv[1], "r");

	if (file == NULL) {
		ERR("fopen");
	}

	for (int i = 2;i < argc;i++) {

		if (strcmp(argv[i], "-c") == 0) {
			if (on_which != NOT_SET) {
				usage();
			}
			else {
				on_which = ON_BOTH;
			}
		}
		else if (strcmp(argv[i], "-v") == 0) {
			if (output_type != NOT_SET) {
				usage();
			}
			else {
				output_type = VERBOSE_OUTPUT;
			}
		}
		else {
			usage();
		}

	}

	if (on_which == NOT_SET) {
		on_which = ON_GPU;
	}

	if (output_type == NOT_SET) {
		output_type = NORMAL_OUTPUT;
	}

	start = (float)clock()/CLOCKS_PER_SEC;

	codes = ReadInput(file);

	end = (float)clock()/CLOCKS_PER_SEC;

	printf("Reading input : %f seconds\n",end-start);

	if (fclose(file)) {
		ERR("fclose");
	}

	start = (float)clock()/CLOCKS_PER_SEC;
    CPUTrie *trie = CreateTrieCPU(codes,&node_count);
    end = (float)clock()/CLOCKS_PER_SEC;
    printf("Building Trie on CPU : %f seconds\n",end-start);

	log_pairs = output_type == VERBOSE_OUTPUT;
	
	if(on_which == ON_BOTH)
		SolveCPU(codes,trie,log_pairs);	
		
	start = (float)clock()/CLOCKS_PER_SEC;
	GPUTrie* gtrie = CreateTrieGPU(trie,node_count);
	end = (float)clock()/CLOCKS_PER_SEC;
 	printf("Converting Trie to a GPU friendly Trie on CPU : %f seconds\n",end-start);

	SolveGPU(codes,gtrie,log_pairs);

	SolveExtra(codes);

	FreeTrie(gtrie);
	FreeTrie(trie);

	free(codes->code);
	free(codes->pair_count);
	free(codes->marked_for_deletion);
	free(codes->count);
	free(codes->pair_id);
	free(codes->next_pair_pos);
	free(codes);

	return EXIT_SUCCESS;
}