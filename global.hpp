#pragma once

#define NOT_SET -1

#define ON_GPU 0
#define ON_BOTH 1

#define NORMAL_OUTPUT 0
#define VERBOSE_OUTPUT 1

#define SEGMENT_SIZE (sizeof(unsigned long long )*8) //rozmiar pojedynczego segmentu, kody beda kompresowane do unsigned long long
#define PAIRS_TO_SHOW 10 //ilosc par do wyswietlenia w przypadku opcji -v

#define ERR(source) (perror(source), fprintf(stderr, "%s:%d\n", __FILE__, __LINE__), exit(EXIT_FAILURE))
// makro do wyswietlania bledow 


struct Codes {
	unsigned long long *code; //wlasciwy kod, zapisany kolumnowo dla coalescingu
	long *pair_count; //ilosc par znalezionych dla danego kodu
	long *count; //ilosc duplikatow danego kodu
	long *marked_for_deletion; //informacja czy dany kod nalezy pominac, poniewaz istnieje duplikat tego kodu
	long *pair_id; //id kodow tworzacych pare z danym kodem, dla kazdego kodu jest zaalokowane miejsce na PAIRS_TO_SHOW par
	long *next_pair_pos; //miejsce ostatniego zapisu id w pair_id +1, wykorzystywana do zapisywania kolejnych par
	long n; //ilosc kodow
	long l; //ilosc segmentow kodu, kazdy segment ma SEGMENT_SIZE bitow
	long remainder; //w ostatnim segmencie moze byc mniej niz SEGMENT_SIZE bitow, ta wartosc to opisuje

};

typedef struct Codes Codes;
