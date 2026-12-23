#include <assert.h>
#include <stdio.h>
#include "geometry.h"

int main(void)
{
    TimeLattice lat;
    assert(!create_time_lattice(&lat, 1));
    assert(create_time_lattice(&lat, 8));

    assert(lat.Nt == 8);
    for (int i = 0; i < lat.Nt; ++i) {
        assert(lat.y[i] == 0.0);
        assert(lat.left[i] == (i + lat.Nt - 1) % lat.Nt);
        assert(lat.right[i] == (i + 1) % lat.Nt);
        lat.y[i] = i + 1.0;
    }

    initialize_lattice(&lat);
    for (int i = 0; i < lat.Nt; ++i)
        assert(lat.y[i] == 0.0);

    free_lattice(&lat);
    assert(!lat.y && !lat.left && !lat.right && lat.Nt == 0);

    assert(create_time_lattice(&lat, 2));
    assert(lat.left[0] == 1 && lat.right[0] == 1);
    free_lattice(&lat);
    puts("Geometry: OK");
    return 0;
}
