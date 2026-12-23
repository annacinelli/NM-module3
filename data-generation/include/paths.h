#ifndef PATHS_H
#define PATHS_H
#include "geometry.h"

#define MICRO_SWEEPS 5

/* Coefficienti costanti durante una simulazione. */
typedef struct {
    double eta;
    double mean_factor;
    double gaussian_std;
} PathParameters;

typedef struct {
    double y;
    double y2;
    double kinetic_naive; /* Termine positivo delle differenze al quadrato. */
    double kinetic;
    double energy;
    double energy_virial;
} PathObservables;

int path_parameters_init(PathParameters *p, double eta);
double local_mean(const TimeLattice *lattice, const PathParameters *p, int i);
void heatbath_single_update(TimeLattice *lattice, const PathParameters *p, int i);
void microcanonical_single_update(TimeLattice *lattice, const PathParameters *p, int i);
void heatbath_sweep(TimeLattice *lattice, const PathParameters *p);
void microcanonical_sweep(TimeLattice *lattice, const PathParameters *p);
void lattice_sweep(TimeLattice *lattice, const PathParameters *p);
double euclidean_action(const TimeLattice *lattice, const PathParameters *p);
PathObservables measure_observables(const TimeLattice *lattice, const PathParameters *p);

/* Output: <y_i y_j>, <y_i^2 y_j^2>, <y_i^3 y_j^3>, <A_i A_j>
   con A(y)=y^3-3y/2 e j=i+lag (mod Nt).
   Restituisce 0 per lag non valido, altrimenti 1. */
int path_correlators(const TimeLattice *lattice, int lag, double out[4]);
#endif
