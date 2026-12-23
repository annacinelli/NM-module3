// Generatore PCG32 e numeri gaussiani con Box-Muller polare.
#include <math.h>
#include "random.h"
#include "pcg32min.h"

#define TWO32 4294967296.0

/* Box-Muller genera due gaussiane: conservo la seconda per la chiamata
   successiva. Il generatore va inizializzato una volta per simulazione. */
static int has_spare = 0;
static double spare = 0.0;

void random_generator_init(uint64_t initstate, uint64_t initseq)
{
    pcg32_srandom_r(&pcg32_random_state, initstate, initseq);
    has_spare = 0;
}

/* Uniforme in [0,1). */
double random_generator_doublenorm_1open(void)
{
    return pcg32_random_r(&pcg32_random_state) / TWO32;
}

/* Uniforme in (0,1). */
double random_generator_doublenorm_open(void)
{
    return (pcg32_random_r(&pcg32_random_state) + 0.5) / TWO32;
}

/* Gaussiana standard N(0,1), metodo polare di Marsaglia. */
double random_generator_gaussian(void)
{
    if (has_spare) {
        has_spare = 0;
        return spare;
    }

    double u, v, s;
    do {
        u = 2.0 * random_generator_doublenorm_open() - 1.0;
        v = 2.0 * random_generator_doublenorm_open() - 1.0;
        s = u*u + v*v;
    } while (s >= 1.0 || s <= 0.0);

    double factor = sqrt(-2.0 * log(s) / s);
    spare = v * factor;
    has_spare = 1;
    return u * factor;
}
