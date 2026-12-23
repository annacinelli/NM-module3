#ifndef RUN_COMMON_H
#define RUN_COMMON_H

typedef enum {
    THERMODYNAMICS,
    SPECTRUM,
    TAU_THERMODYNAMICS,
    TAU_SPECTRUM
} RunMode;

/* Gestione comune di argomenti, aggiornamenti, salvataggi e log. */
int run_simulation(int argc, char **argv, RunMode mode);

#endif
