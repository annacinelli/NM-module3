#include <assert.h>
#include <math.h>
#include <stdio.h>
#include "random.h"

int main(void)
{
    random_generator_init(42, 17);
    for (int i = 0; i < 10000; ++i) {
        double u = random_generator_doublenorm_1open();
        double v = random_generator_doublenorm_open();
        assert(u >= 0.0 && u < 1.0);
        assert(v > 0.0 && v < 1.0);
    }

    /* Controllo riproducibilita, incluso il reset della gaussiana in cache. */
    random_generator_init(123, 123);
    double g1 = random_generator_gaussian();
    double g2 = random_generator_gaussian();
    random_generator_init(123, 123);
    assert(g1 == random_generator_gaussian());
    random_generator_init(123, 123);
    assert(g1 == random_generator_gaussian());
    assert(g2 == random_generator_gaussian());

    const int n = 200000;
    double sum = 0.0, sum2 = 0.0;
    for (int i = 0; i < n; ++i) {
        double g = random_generator_gaussian();
        assert(isfinite(g));
        sum += g;
        sum2 += g*g;
    }
    double mean = sum/n;
    double variance = sum2/n - mean*mean;
    assert(fabs(mean) < 0.015);
    assert(fabs(variance - 1.0) < 0.025);
    printf("Random: OK (mean=%.6f, variance=%.6f)\n", mean, variance);
    return 0;
}
