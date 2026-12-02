#include <stdio.h>
#include "CPUTrie.hpp"
#include <stdlib.h>
#include <time.h>
#include <type_traits>
#include "../Verbose/verbose.hpp"

CPUTrie* MallocNode(long* node_count){
    //alokacja oraz inicjalizacja wierzcholka
    //przy kazdej alokacji zwiekszany jest node_count - ilosc wierzcholkow
    //jest to bardzo wazne przy tworzeniu drzewa na GPU
    CPUTrie *node = (CPUTrie*)malloc(sizeof(CPUTrie));

    if(node == NULL){
        ERR("malloc");
    }

    node->next[0] = NULL;
    node->next[1] = NULL;
    node->id = -1;
    (*node_count)++;

    return node;
}

CPUTrie* CreateTrieCPU(Codes* codes,long* node_count){

    //funkcja tworzaca trie dla implementacji na cpu
    //przechodzimy po drzewie kazdym kodem, jesli trafiamy na NULL to tworzymy nowy wierzcholek
    
    //dzieku takiemu podejsciu mozna latwo zidentyfikowac duplikaty
    //nie trafimy na zaden NULL - kod jest duplikatem

    CPUTrie *trie = MallocNode(node_count);
    trie->id = -1;
    CPUTrie *cur;
    long n = codes->n;
    long l = codes->l;
    long unsigned r = codes->remainder;
    long unsigned bound = SEGMENT_SIZE;
    long long unsigned num;
    long long unsigned mask;
    long long unsigned bit;
    
    for(int i = 0;i<n;i++){
        cur = trie;
        for(int j = 0;j<l;j++){
            mask = (long)1 << (SEGMENT_SIZE -1);
            num = codes->code[n*j + i];

            if(j == l-1){
                bound = r;
            }else{
                bound = SEGMENT_SIZE;
            }
            for(long unsigned int k = 0;k<bound;k++){
                bit = num & mask;
                mask >>=1;
                bit >>= (SEGMENT_SIZE -k -1);
                if(cur->next[bit] == NULL){
                    cur->next[bit] = MallocNode(node_count);
                }
                cur = cur->next[bit];
                
            }
            
        }
        if(cur->id != -1){ // trafilismy na lisc nalezacy do innego kodu, oznacza to ze istnieje duplikat
            codes->marked_for_deletion[cur->id]=1; //oznaczamy kod jako duplikat
            codes->count[i] += codes->count[cur->id];  //zwiekszamy licznosc kodu zduplikowanego
        }else{
            codes->count[i] = 1;// w p.p. nie znalezlismy zadnego duplikatu, licznosc kodu to 1
        }

        cur->id = i; 
    }

    
    return trie;
}

template <bool log_pairs>
void FindPairsCPU(Codes* codes,CPUTrie* trie){

    //funkcja zliczajaca pary
    //jest troszke mniej zoptymalizowana niz wersja na GPU
    //najwazniejsza roznica jest fakt, ze funkcja znajduje kazda pare dwukrotnie
    //oznacza to ze koncowy wynik nalezy podzielic przez 2
    //dodatkowo w przypadku opcji -v, jesli zostanie wyswietlona para (a,b), to moze byc tez wyswietlona para (b,a)

    //funkcja dziala prawie identycznie do tej na gpu
    //roznice to zmiana trasy dla kazdego znaku oraz niezapisywanie poprzednich sciezek

    long n = codes->n;
    long l = codes->l;
    CPUTrie *cur;
    long unsigned int r = codes->remainder;
    long unsigned int bound = SEGMENT_SIZE;
    long unsigned int num;
    long unsigned int mask;
    long unsigned int bit;
    long unsigned int change;
    long id;
    long unsigned int full = (l-1)*SEGMENT_SIZE + codes->remainder;

    for(int i = 0;i<n;i++){
        
        if(codes->marked_for_deletion[i])
            continue;

        for(change = 0;change<full;change++){
            cur = trie;
        
            for(int j = 0;j<l;j++){
                mask = (long unsigned int)1 << (SEGMENT_SIZE -1);
                num = codes->code[n*j + i];

                if(j == l-1){
                    bound = r;
                }else{
                    bound = SEGMENT_SIZE;
                }

                for(long unsigned int k = 0;k<bound;k++){
                    bit = num & mask;
                    mask >>=1;
                    bit >>= (SEGMENT_SIZE -k -1);

                    if(j*SEGMENT_SIZE +k == change)
                        bit = 1-bit;

                    cur = cur->next[bit];
                
                    if(cur == NULL){
                        break;
                    }
                }
            
                if(cur == NULL)
                    break;
            }

            if(cur != NULL){
                id = cur->id;
                codes->pair_count[id]+= codes->count[i];
                if(log_pairs){
                    if(codes->next_pair_pos[id] < PAIRS_TO_SHOW){
                        codes->pair_id[n*codes->next_pair_pos[id] + id] = i;
                        codes->next_pair_pos[id]++;
                    }                 
                }
                
            }
        }       
    }
}

void FreeTrie(CPUTrie* trie){

    if(trie->next[0] != NULL){
        FreeTrie(trie->next[0]);
    }

    if(trie->next[1] != NULL){
        FreeTrie(trie->next[1]);
    }

    free(trie);
}

void SolveCPU(Codes* codes, CPUTrie* trie,bool log_pairs){

    //funkcja wywolujaca wlasciwa funkcje
    //takze mierzy czas

    float start,end;
    long long count = 0;
    
    start = (float)clock()/CLOCKS_PER_SEC;
    if(log_pairs)
        FindPairsCPU<true>(codes,trie);
    else
        FindPairsCPU<false>(codes,trie);
    end = (float)clock()/CLOCKS_PER_SEC;

    printf("Finding pairs on CPU : %f seconds\n",end-start);
	for(int i = 0;i<codes->n;i++){
		count += codes->pair_count[i];
	}
	count /=2;
	printf("Number of pairs found on CPU : %lld\n",count);

    if(log_pairs)
        OutputVerbose(codes);

    WipePairs(codes);

}

void WipePairs(Codes* codes){ 
    //usuwanie znalezionych par, dowod poprawnego dzialania algorytmu na GPU
    for(int i = 0;i<codes->n;i++){
		codes->pair_count[i] = 0;
        codes->next_pair_pos[i] = 0;
	}

}

