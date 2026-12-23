#include <assert.h>
#include <math.h>
#include <stdio.h>
#include "geometry.h"
#include "paths.h"
#include "random.h"

static void close_to(double actual, double expected, double tolerance)
{
    assert(fabs(actual - expected) < tolerance);
}

/* Valore analitico esatto a Nt FINITO, dalla matrice quadratica
   dell'azione: autovalori eta + 4 sin^2(pi*k/Nt)/eta. */
static double exact_y2(int Nt, double eta)
{
    double sum = 0.0;
    const double pi = acos(-1.0);
    for (int k = 0; k < Nt; ++k) {
        double s = sin(pi*k/Nt);
        sum += 1.0 / (eta + 4.0*s*s/eta);
    }
    return sum/Nt;
}

int main(void)
{
    TimeLattice lat;
    PathParameters p;
    assert(create_time_lattice(&lat, 10));
    assert(!path_parameters_init(&p, 0.0));
    assert(path_parameters_init(&p, 0.5));

    close_to(p.mean_factor, 1.0/2.25, 1e-14);
    close_to(p.gaussian_std*p.gaussian_std, 0.5/2.25, 1e-14);

    for (int i = 0; i < lat.Nt; ++i)
        lat.y[i] = 0.2*i - 0.5;

    double action = euclidean_action(&lat, &p);
    for (int i = 0; i < lat.Nt; ++i) {
        double old = lat.y[i];
        microcanonical_single_update(&lat, &p, i);
        close_to(euclidean_action(&lat, &p), action, 1e-12);
        microcanonical_single_update(&lat, &p, i);
        close_to(lat.y[i], old, 1e-12);
    }
    microcanonical_sweep(&lat, &p);
    close_to(euclidean_action(&lat, &p), action, 1e-12);

    /* Configurazione costante: differenze nulle, correlatori noti. */
    for (int i = 0; i < lat.Nt; ++i) lat.y[i] = 2.0;
    close_to(euclidean_action(&lat, &p), 10.0, 1e-12);
    PathObservables obs = measure_observables(&lat, &p);
    close_to(obs.y, 2.0, 1e-12);
    close_to(obs.y2, 4.0, 1e-12);
    close_to(obs.kinetic, 1.0, 1e-12);
    close_to(obs.energy, 3.0, 1e-12);
    close_to(obs.energy_virial, 4.0, 1e-12);

    double c[4];
    assert(path_correlators(&lat, 3, c));
    close_to(c[0], 4.0, 1e-12);
    close_to(c[1], 16.0, 1e-12);
    close_to(c[2], 64.0, 1e-12);
    close_to(c[3], 25.0, 1e-12);
    assert(!path_correlators(&lat, lat.Nt, c));

    /* Configurazione non uniforme: confronto con implementazione diretta. */
    for (int i = 0; i < lat.Nt; ++i) lat.y[i] = 0.1*i - 0.3;
    for (int lag = 0; lag < lat.Nt; ++lag) {
        double ref[4] = {0};
        assert(path_correlators(&lat, lag, c));
        for (int i = 0; i < lat.Nt; ++i) {
            double a = lat.y[i], b = lat.y[(i + lag) % lat.Nt];
            ref[0] += a*b;
            ref[1] += a*a*b*b;
            ref[2] += a*a*a*b*b*b;
            ref[3] += (a*a*a-1.5*a)*(b*b*b-1.5*b);
        }
        for (int j = 0; j < 4; ++j) close_to(c[j], ref[j]/lat.Nt, 1e-12);
    }

    /* Test statistico breve: distribuzione di equilibrio a Nt finito.
       Non sostituisce la futura analisi di blocking/termalizzazione. */
    random_generator_init(700001, 700001);
    initialize_lattice(&lat);
    for (int j = 0; j < 2000; ++j) lattice_sweep(&lat, &p);
    double sum_y = 0.0, sum_y2 = 0.0, sum_H = 0.0;
    const int samples = 100000;
    for (int j = 0; j < samples; ++j) {
        lattice_sweep(&lat, &p);
        obs = measure_observables(&lat, &p);
        sum_y += obs.y;
        sum_y2 += obs.y2;
        sum_H += obs.energy;
    }
    double theory = exact_y2(lat.Nt, p.eta);
    close_to(sum_y/samples, 0.0, 0.025);
    close_to(sum_y2/samples, theory, 0.025);
    close_to(sum_H/samples, theory, 0.04);
    printf("Paths: OK (<y>=%.6f, <y^2>=%.6f, <H'>=%.6f, exact finite Nt=%.6f)\n",
           sum_y/samples, sum_y2/samples, sum_H/samples, theory);
    free_lattice(&lat);
    return 0;
}
