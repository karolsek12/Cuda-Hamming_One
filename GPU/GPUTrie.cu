#include "GPUTrie.cuh"
#include <stdio.h>
#include <stdlib.h>
#include <cuda.h>
#include "../Verbose/verbose.hpp"
#include <thrust/reduce.h>
#include <thrust/execution_policy.h>

GPUTrie* CreateTrieGPU(CPUTrie* trie,long node_count){
    //funkcja tworzaca strukture opisana w GPUTrie.cuh, bazujac na drzewie stworzonym na cpu
    //jest to po prostu BFS po drzewie cpu
    //dzieki BFS mozemy latwo zapisac drzewo w postaci ciaglej tablicy
    //taka struktura jest o wiele bardziej wydajna niz struktura posiadajaca pointery do kolejnych struktur

    GPUTrie *gtrie = (GPUTrie*)malloc(sizeof(GPUTrie));
    gtrie->next = (long*)malloc(sizeof(long)*node_count*2);
    gtrie->id = (long*)malloc(sizeof(long)*node_count);

    CPUTrie **queue = (CPUTrie**)malloc(sizeof(CPUTrie*)*node_count); // kolejka wierzcholkow
    long *ids = (long*)malloc(sizeof(long)*node_count); //kolejka id wierzcholkow
    CPUTrie *cur; // wierzcholek ostatnio wyjety z kolejki
    long pos; // id ostatnio wyjety z kolejki ids
    long counter = 0; //licznik nadajacy znalezionym wierzcholkom ich id
    long pops = 0; //ilosc elementow wyjetych z kolejki
    long qcount = 0; //ilosc elementow aktualnie w kolejce

    //kolejka nie 'przesuwa' elementow, jesli jakis element zostal dodany do kolejki to juz tam zostaje
    //pozycja 'glowy' kolejki jest wyliczana na podstawie pops i qcount

    queue[0] = trie;
    qcount++;

    gtrie->id[0] = -1;
    gtrie->next[0] = -1;
    gtrie->next[node_count] = -1;
    ids[0] = 0;
    counter++;

    while(qcount >0){

        cur = queue[pops];
        pos = ids[pops];
        qcount--;
        pops++;

        for(int i = 0;i<2;i++){
            if(cur->next[i] != NULL){
                queue[pops+qcount] = cur->next[i];
                ids[pops+qcount] = counter;
                gtrie->id[counter] = -1;
                gtrie->next[counter] = -1;
                gtrie->next[node_count + counter] = -1;
                gtrie->next[node_count*i + pos] = counter;
                counter++;
                qcount++;
            }
        }

        if(cur->next[0] == NULL && cur->next[1] == NULL){
            gtrie->id[pos] = cur->id; //zapis id do liscia
        }


    }

    free(queue);
    free(ids);

    gtrie->node_count = node_count;

    return gtrie;
}

template <bool log_pairs>
__global__ void FindPairsGPU(Codes codes, GPUTrie trie){

    //kernel jest wykonywany dla n watkow, n - ilosc kodow

    //kernel przechodzi przez drzewo trie, wybierajac wierzcholki odpowiadajace kodowi
    //w pewnym momencie zmienia trase, jesli reszta trasy trafi na jakis lisc, oznacza to ze znalezlismy pare
    //lisc posiada id kodu, dzieki temu latwo zapisac znaleziona pare

    //w dokumentacji wstepnej sposob zmiany trasy byl bardzo prymitywny, wykonywany dla kazdego mozliwego znaku
    //w tym kernelu trasa jest zmieniana tylko gdy w kodzie znaleziono 1
    //dzieki takiemu podejsciu kazda para zostanie znaleziona tylko raz
    
    //w kolejnych iteracjach sciezka jest odtwarzana na podstawie poprzedniej podrozy
    //np. jesli w iteracji k, sciezka 'zmienila trase' na i-tej pozycji to w iteracji k+1 sciezka zaczyna sie od i-1 pozycji

    //zapamietywanie sciezek oraz zmienianie tras tylko dla 1, bardzo zmniejsza mozliwosci na coalescing 
    //oraz zwieksza dywergencje watkow, jednakze takie optymalizacje pozytywnie wplywaja na predkosc dzialania programu

    //bez tych optymalizacji kernel trwal ~2s do 4s (testowane na gpunode3)
    //obecnie kernel trwa < ~1s (testowane na gpunode3)


    //w dokumentacji wstepnej byl opisany pomysl wykonywania kernela dla kazdej pary n i k, gdzie k to moment zmiany trasy
    //powodowaloby to jednak kolizje w zapisie, implementacja dla samego n nie ma takiego problemu

    long tid = blockIdx.x * blockDim.x + threadIdx.x;
    long cur = 0;
    long n = codes.n;
    long l = codes.l;
    long unsigned int r = codes.remainder;
    long unsigned int bound = SEGMENT_SIZE;
    long long unsigned num;
    long long unsigned mask;
    long long unsigned bit;
    long ones = 0;
    long id;
    long node_count = trie.node_count;
    long long unsigned start_mask = (long long unsigned)1 << (SEGMENT_SIZE -1);
    long cached_path = 0; //id zapisanego ostatniego wierzcholka z poprzedniej iteracji przed 'zmiana trasy'
    long segment_start = 0; //pozycja segmentu kodu, liczona od najbardziej znaczacego bitu 
    long bit_start = 0;// pozycja w segmencie, liczona od najbardziej znaczacego bitu
    bool changed_path; // czy w danej iteracji juz zmieniono trase
    bool first_iter; 
    bool skip_first;// w kolejnych iteracjach nalezy pominac pierwsze znalezionie 1, w p.p. kazda trasa bylaby taka sama
    long unsigned int k;


    if(tid >= n){
        return;
    }
    if(codes.marked_for_deletion[tid]) // omijamy duplikaty
        return;

    for(long i = 0;i<l;i++){
        ones += __popcll(codes.code[n*i+ tid]); //zliczanie 1
        //kolumnowe ulozenie codes - coalescing
    }

    for(int i = 0;i<ones;i++){

        cur = cached_path;
        changed_path = false;
        first_iter = true;
        skip_first = true;

        if(i == 0){
            skip_first = false; // w pierwszej iteracji nie pomijamy pierwszej 1
        }
     
        for(long j = segment_start;j<l;j++){
            mask = start_mask;
            num = codes.code[n*j + tid];

            if(j == l-1){ //w ostatnim segmencie bedzie mniej niz SEGMENT_SIZE bitow do analizowania
                bound = r;
            }else{
                bound = SEGMENT_SIZE;
            }
            
            k = 0;
            if(first_iter){ // na poczatku kazdej nowej iteracji jestesmy prawdopodonie w srodku jakiegos segmentu
                k = bit_start; // dlatego nalezy to inaczej obsluzyc
                first_iter = false;
                mask >>=k;
            }
            for(;k<bound;k++){
                bit = num & mask;
                mask >>=1;

                if(bit!= 0 && !changed_path){
                    if(skip_first){
                        skip_first = false;
                        bit >>= (SEGMENT_SIZE -k -1);
                    }else{
                        bit = 0;
                        changed_path = true;
                    }
                }else{
                    bit >>= (SEGMENT_SIZE -k -1); // wyciagamy bit, zeby wiedziec czy to 1 czy 0
                }

                cur = trie.next[bit*node_count + cur];
                
                if(cur == -1){ // jesli trafimy na lisc nieodpowiadajacy zadnemu kodowi to nalezy przerwac iteracje
                    break;
                }

                if(!changed_path){
                    cached_path = cur; //zapamietywanie sciezki
                    bit_start = (k+1)%bound;
                }
            }
            
            if(cur == -1){
                break;
            }
            
            if(!changed_path){
                segment_start = j+1;
            }
        }

        if(cur != -1 && changed_path){
            id = trie.id[cur];
            codes.pair_count[tid]+=codes.count[id]; //dodajemy tyle par ile istnieje duplikatow

            if(log_pairs){ //zapisywanie pary w przypadku opcji -v
                //kernel znajduje kazda pare tylko raz, oznacza to ze kazda para zostanie wyswietlona tylko raz
                if(codes.next_pair_pos[tid] < PAIRS_TO_SHOW){
                    codes.pair_id[n*codes.next_pair_pos[tid] + tid] = id;
                    codes.next_pair_pos[tid]++;
                }       
            }
        }
         
    }       

}

void FreeTrie(GPUTrie* trie){
    free(trie->next);
    free(trie->id);
    free(trie);
}

void SolveGPU(Codes* codes, GPUTrie* trie,bool log_pairs){

    //funkcja wykonujaca pomiary i alokujaca pamiec na karcie

    cudaEvent_t start;
    cudaEvent_t end;
    float time;

    cudaEventCreate(&start);
    cudaEventCreate(&end);

    long n = codes->n;
    long l = codes->l;
    long node_count = trie->node_count;
    cudaError_t cudaStatus;

    Codes d_codes;
    GPUTrie d_trie;

    long long unsigned* d_code;
	long* d_pair_count;
	long* d_count;
	long* d_marked_for_deletion;
    long* d_pair_id;
	long* d_next_pair_pos;

    long* d_next;
    long* d_id;

    int threads_per_block;
    int blocks;

    long long count = 0;


   
    cudaStatus = cudaMalloc(&d_code, sizeof(long long unsigned )*n*l);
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

    cudaStatus = cudaMalloc(&d_count, sizeof(long)*n);
	if (cudaStatus != cudaSuccess)
	{
        fprintf(stderr, "cudaMalloc error");
		goto ERROR;
	}

    cudaStatus = cudaMalloc(&d_marked_for_deletion, sizeof(long)*n);
	if (cudaStatus != cudaSuccess)
	{
        fprintf(stderr, "cudaMalloc error");
		goto ERROR;
	}

    if(log_pairs){

        cudaStatus = cudaMalloc(&d_pair_id, sizeof(long)*n*PAIRS_TO_SHOW);
	    if (cudaStatus != cudaSuccess)
	    {
            fprintf(stderr, "cudaMalloc error");
		    goto ERROR;
	    }

        cudaStatus = cudaMalloc(&d_next_pair_pos, sizeof(long)*n);
	    if (cudaStatus != cudaSuccess)
	    {
            fprintf(stderr, "cudaMalloc error");
		    goto ERROR;
	    }

        
    }

    cudaStatus = cudaMalloc(&d_next, sizeof(long)*node_count*2);
	if (cudaStatus != cudaSuccess)
	{
        fprintf(stderr, "cudaMalloc error");
		goto ERROR;
	}
    
    cudaStatus = cudaMalloc(&d_id, sizeof(long)*node_count);
	if (cudaStatus != cudaSuccess)
	{
        fprintf(stderr, "cudaMalloc error");
		goto ERROR;
	}

    cudaEventRecord(start, 0);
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

    cudaStatus = cudaMemcpy(d_count, codes->count , sizeof(long)*n,cudaMemcpyHostToDevice);
    if (cudaStatus != cudaSuccess)
	{
         fprintf(stderr,"cudaMemcpy error");
		goto ERROR;
	}

    cudaStatus = cudaMemcpy(d_marked_for_deletion, codes->marked_for_deletion , sizeof(long)*n,cudaMemcpyHostToDevice);
    if (cudaStatus != cudaSuccess)
	{
        fprintf(stderr,"cudaMemcpy error");
		goto ERROR;
	}

    if(log_pairs){
        cudaStatus = cudaMemcpy(d_next_pair_pos, codes->next_pair_pos , sizeof(long)*n,cudaMemcpyHostToDevice);
        if (cudaStatus != cudaSuccess)
	    {
            fprintf(stderr,"cudaMemcpy error");
		    goto ERROR;
	    }
    }

    cudaStatus = cudaMemcpy(d_next, trie->next , sizeof(long)*node_count*2,cudaMemcpyHostToDevice);
    if (cudaStatus != cudaSuccess)
	{
        fprintf(stderr,"cudaMemcpy error");
		goto ERROR;
	}

    cudaStatus = cudaMemcpy(d_id, trie->id, sizeof(long)*node_count,cudaMemcpyHostToDevice);
    if (cudaStatus != cudaSuccess)
	{
        fprintf(stderr,"cudaMemcpy error");
		goto ERROR;
	}
    cudaEventRecord(end, 0);

    cudaEventSynchronize(end);

    cudaEventElapsedTime(&time, start, end);

    printf("Copying data from host to device: %f seconds\n",time/1000.0);

    d_trie.next = d_next;
    d_trie.id = d_id;
    d_trie.node_count = node_count;

    d_codes.code = d_code;
    d_codes.pair_count = d_pair_count;
    d_codes.count = d_count;
    d_codes.marked_for_deletion = d_marked_for_deletion;
    d_codes.pair_id = d_pair_id;
    d_codes.next_pair_pos = d_next_pair_pos;
    d_codes.n = n;
    d_codes.l = l;
    d_codes.remainder = codes->remainder;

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

    cudaEventRecord(start, 0);
    if(log_pairs){
        FindPairsGPU<true><<<blocks,threads_per_block>>>(d_codes,d_trie);
    }else{
        FindPairsGPU<false><<<blocks,threads_per_block>>>(d_codes,d_trie);
    }
    cudaEventRecord(end, 0);
    cudaEventSynchronize(end);

    cudaStatus= cudaGetLastError();
    if(cudaStatus != cudaSuccess){
        fprintf(stderr, "kernel error");
		goto ERROR;
    }

    cudaEventElapsedTime(&time, start, end);
    printf("Finding pairs on GPU : %f seconds\n",time/1000.0);

    cudaStatus = cudaDeviceSynchronize();
	if (cudaStatus != cudaSuccess)
	{
		fprintf(stderr, "cudaSynchronize error");
		goto ERROR;
	}

    if(log_pairs){
        cudaEventRecord(start, 0);
        cudaStatus = cudaMemcpy(codes->pair_id, d_codes.pair_id, sizeof(long)*n*PAIRS_TO_SHOW,cudaMemcpyDeviceToHost);
        if (cudaStatus != cudaSuccess)
	    {
            fprintf(stderr,"cudaMemcpy error");
		    goto ERROR;
	    }

        cudaStatus = cudaMemcpy(codes->next_pair_pos, d_codes.next_pair_pos, sizeof(long)*n,cudaMemcpyDeviceToHost);
        if (cudaStatus != cudaSuccess)
	    {
            fprintf(stderr,"cudaMemcpy error");
		    goto ERROR;
	    }


        cudaEventRecord(end, 0);
        cudaEventSynchronize(end);
        cudaEventElapsedTime(&time, start, end);
        printf("Copying data from device to host : %f seconds\n",time/1000.0);
    }
    
    
    count = thrust::reduce(thrust::device,d_pair_count, d_pair_count + n, (long long)0); //sumowanie wszystkich par za pomoca thrust

	printf("Number of pairs found on GPU : %lld\n",count);


    if(log_pairs)
        OutputVerbose(codes);

    ERROR:

        cudaEventDestroy(start);
        cudaEventDestroy(end);

        if(log_pairs){
            cudaFree(d_pair_id);
            cudaFree(d_next_pair_pos);
        }

        cudaFree(d_next);
        cudaFree(d_id);
        cudaFree(d_code);
        cudaFree(d_pair_count);
        cudaFree(d_count);
        cudaFree(d_marked_for_deletion);

}