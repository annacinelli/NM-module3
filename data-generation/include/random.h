#ifndef RANDOM_H
#define RANDOM_H
#include <stdint.h>

void random_generator_init(uint64_t initstate, uint64_t initseq);
double random_generator_doublenorm_1open(void);
double random_generator_doublenorm_open(void);
double random_generator_gaussian(void);
#endif
