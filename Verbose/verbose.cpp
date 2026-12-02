#include "verbose.hpp"
#include <stdlib.h>
#include <stdio.h>

void PrintBinary(Codes* codes, long id){

    //funkcja wypisujaca na stdout kod o danym id w postaci liczby binarnej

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

void OutputPair(Codes* codes, long id1, long id2,long pair_num){

    printf("Pair %ld:\n",pair_num+1);
    PrintBinary(codes,id1);
    printf("\n");
    PrintBinary(codes,id2);
    printf("\n");

}


void OutputVerbose(Codes* codes){

    long n = codes->n;
    long pairs[2*PAIRS_TO_SHOW];
    long saved = 0;
    long amount;

    for(long i = 0;i<n && saved < PAIRS_TO_SHOW;i++){

        amount = codes->next_pair_pos[i];
        if(amount> 0){
            for(long j = 0;j<amount && saved < PAIRS_TO_SHOW;j++){
                pairs[2*saved] = i;
                pairs[2*saved+1] = codes->pair_id[n*j + i];
                saved++;
            }
        }
    }

    printf("Printing %d pairs found\n",PAIRS_TO_SHOW);
    printf("####################\n");
    for(long i = 0;i<saved;i++){
        OutputPair(codes, pairs[2*i],pairs[2*i+1],i);
    }
    printf("####################\n");
}