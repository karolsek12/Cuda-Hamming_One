#pragma once

#define NOT_SET -1

#define ON_GPU 0
#define ON_BOTH 1

#define NORMAL_OUTPUT 0
#define VERBOSE_OUTPUT 1

#define SEGMENT_SIZE (sizeof(long long unsigned)*8)
#define PAIRS_TO_SHOW 10

#define ERR(source) (perror(source), fprintf(stderr, "%s:%d\n", __FILE__, __LINE__), exit(EXIT_FAILURE))



struct Codes {
	long long unsigned* code;
	long* pair_count;
	long* count;
	long* marked_for_deletion;
	long* pair_id;
	long* next_pair_pos;
	long n;
	long l;
	long remainder;

};

typedef struct Codes Codes;
