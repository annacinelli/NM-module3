// Allocazione e geometria del reticolo temporale.
#include <stdint.h>
#include <stdlib.h>
#include "geometry.h"

/* In caso di successo restituisce 1; in caso di errore restituisce 0.
   Da chiamare su una struttura non ancora allocata. */
int create_time_lattice(TimeLattice *lattice, int Nt)
{
    if (!lattice) return 0;
    *lattice = (TimeLattice){0};

    if (Nt < 2 ||
        (size_t)Nt > SIZE_MAX / sizeof(double) ||
        (size_t)Nt > SIZE_MAX / sizeof(int))
        return 0;

    lattice->Nt = Nt;
    lattice->y = malloc((size_t)Nt * sizeof *lattice->y);
    lattice->left = malloc((size_t)Nt * sizeof *lattice->left);
    lattice->right = malloc((size_t)Nt * sizeof *lattice->right);

    if (!lattice->y || !lattice->left || !lattice->right) {
        free_lattice(lattice);
        return 0;
    }

    /* Calcolo una sola volta gli indici dei vicini periodici. */
    for (int i = 0; i < Nt; ++i) {
        lattice->left[i] = (i == 0) ? Nt - 1 : i - 1;
        lattice->right[i] = (i == Nt - 1) ? 0 : i + 1;
    }

    initialize_lattice(lattice);
    return 1;
}

/* Cold start: tutti i valori iniziali sono nulli. */
void initialize_lattice(TimeLattice *lattice)
{
    for (int i = 0; i < lattice->Nt; ++i)
        lattice->y[i] = 0.0;
}

void free_lattice(TimeLattice *lattice)
{
    if (!lattice) return;
    free(lattice->y);
    free(lattice->left);
    free(lattice->right);
    *lattice = (TimeLattice){0};
}
