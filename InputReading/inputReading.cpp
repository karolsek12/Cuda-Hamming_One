#include <stdio.h>
#include "inputReading.hpp"
#include <stdlib.h>

Codes *ReadInput(FILE* input){

    char buf[MAX];
    int comma = -1;
    int pos = 0;
    long n;
    long l;
    Codes* codes;
    long real_l;
    long remainder;

    do{
        if(fread(buf+pos,1,1,input) == 0)
            ERR("fread");
        
        if(buf[pos] == ',')
            comma = pos;
        
    }while(buf[pos++] != CR);

    if(fseek(input,-1,SEEK_CUR))
        ERR("fseek");


    n = strtol(buf,NULL,10);

    l = strtol(buf+comma+1,NULL,10);

    codes = (Codes*)malloc(sizeof(Codes));

    if(codes == NULL)
        ERR("malloc");

    codes->n = n;

    real_l = l/SEGMENT_SIZE;

    remainder = l - real_l*SEGMENT_SIZE;

    if(remainder != 0){
        real_l++;
    }else{
        remainder = SEGMENT_SIZE;
    }
    

    codes->l = real_l;
    codes->remainder = remainder;

    codes->code = (long long unsigned*)malloc(sizeof(long long unsigned)*real_l*n);
    if(codes->code == NULL)
        ERR("malloc");
    codes->pair_count = (long*)malloc(sizeof(long)*n);
    if(codes->pair_count == NULL)
        ERR("malloc");
    codes->marked_for_deletion = (long*)malloc(sizeof(long)*n);
    if(codes->marked_for_deletion == NULL)
        ERR("malloc");
    codes->count = (long*)malloc(sizeof(long)*n);
    if(codes->count == NULL)
        ERR("malloc");
    codes->pair_id = (long*)malloc(sizeof(long)*n*PAIRS_TO_SHOW);
    if(codes->pair_id == NULL)
        ERR("malloc");
    codes->next_pair_pos = (long*)malloc(sizeof(long)*n);
    if(codes->next_pair_pos == NULL)
        ERR("malloc");

    if(codes->code == NULL)
        ERR("malloc");

    if(codes->pair_count == NULL)
        ERR("malloc");

    if(codes->marked_for_deletion == NULL)
        ERR("malloc");

    if(codes->count== NULL)
        ERR("malloc");


    for(int i = 0;i<n;i++){
        
        codes->next_pair_pos[i] = 0;
        codes->pair_count[i] = 0;
        codes->marked_for_deletion[i] = 0;

        if(fseek(input,2,SEEK_CUR))
            ERR("fseek");

        for(int j = 0;j<real_l-1;j++){

            if(fread(buf,1,SEGMENT_SIZE,input)!= SEGMENT_SIZE)
                ERR("fread");
            
            buf[SEGMENT_SIZE] = 0;

            codes->code[n*j + i] = strtoull(buf,NULL,2);
    
        }

        if(fread(buf,1,(size_t)remainder,input)!= (size_t)remainder)
            ERR("fread");

        for(size_t j = remainder;j<SEGMENT_SIZE;j++){
            buf[j] = '0';
        }

        buf[SEGMENT_SIZE] = 0;

        codes->code[n*(real_l-1) + i] = strtoull(buf,NULL,2);
    }

    return codes;
}