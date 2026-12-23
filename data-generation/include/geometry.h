#ifndef GEOMETRY_H
#define GEOMETRY_H

/* Reticolo temporale 1D, con condizioni periodiche. */
typedef struct {
    int Nt;
    double *y;
    int *left;
    int *right;
} TimeLattice;

int create_time_lattice(TimeLattice *lattice, int Nt);
void initialize_lattice(TimeLattice *lattice);
void free_lattice(TimeLattice *lattice);
#endif
