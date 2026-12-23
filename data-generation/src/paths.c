// Campionamento dell'azione euclidea dell'oscillatore armonico.
#include <math.h>
#include "paths.h"
#include "random.h"

int path_parameters_init(PathParameters *p, double eta)
{
    if (!p || !isfinite(eta) || eta <= 0.0) return 0;

    double denominator = 2.0 + eta*eta;
    if (!isfinite(denominator)) return 0;
    double variance = eta / denominator;
    if (variance <= 0.0) return 0;

    p->eta = eta;
    p->mean_factor = 1.0 / denominator;
    p->gaussian_std = sqrt(variance);
    return 1;
}

/* Media della distribuzione condizionata del sito i,
   dati i valori correnti dei due vicini. */
double local_mean(const TimeLattice *lattice, const PathParameters *p, int i)
{
    return p->mean_factor *
           (lattice->y[lattice->left[i]] + lattice->y[lattice->right[i]]);
}

/* Campionamento esatto della distribuzione condizionata gaussiana. */
void heatbath_single_update(TimeLattice *lattice, const PathParameters *p, int i)
{
    double mu = local_mean(lattice, p, i);
    lattice->y[i] = mu + p->gaussian_std * random_generator_gaussian();
}

/* Riflessione intorno a mu: lascia invariata l'azione euclidea. */
void microcanonical_single_update(TimeLattice *lattice, const PathParameters *p, int i)
{
    double mu = local_mean(lattice, p, i);
    lattice->y[i] = 2.0 * mu - lattice->y[i];
}

void heatbath_sweep(TimeLattice *lattice, const PathParameters *p)
{
    for (int i = 0; i < lattice->Nt; ++i)
        heatbath_single_update(lattice, p, i);
}

void microcanonical_sweep(TimeLattice *lattice, const PathParameters *p)
{
    for (int i = 0; i < lattice->Nt; ++i)
        microcanonical_single_update(lattice, p, i);
}

/* Un aggiornamento Monte Carlo completo:
   una sweep heat-bath e cinque sweep microcanoniche. */
void lattice_sweep(TimeLattice *lattice, const PathParameters *p)
{
    heatbath_sweep(lattice, p);
    for (int j = 0; j < MICRO_SWEEPS; ++j)
        microcanonical_sweep(lattice, p);
}

/* Azione adimensionale S_E/hbar. */
double euclidean_action(const TimeLattice *lattice, const PathParameters *p)
{
    double sum = 0.0;
    double eta = p->eta;
    for (int i = 0; i < lattice->Nt; ++i) {
        double y = lattice->y[i];
        double d = lattice->y[lattice->right[i]] - y;
        sum += 0.5 * (eta*y*y + d*d/eta);
    }
    return sum;
}

/* Calcolo tutte le osservabili termodinamiche in un'unica scansione. */
PathObservables measure_observables(const TimeLattice *lattice, const PathParameters *p)
{
    double sum_y = 0.0, sum_y2 = 0.0, sum_d2 = 0.0;

    for (int i = 0; i < lattice->Nt; ++i) {
        double y = lattice->y[i];
        double d = lattice->y[lattice->right[i]] - y;
        sum_y += y;
        sum_y2 += y*y;
        sum_d2 += d*d;
    }

    double inv_Nt = 1.0 / lattice->Nt;
    double inv_eta = 1.0 / p->eta;
    PathObservables obs;
    obs.y = sum_y * inv_Nt;
    obs.y2 = sum_y2 * inv_Nt;
    obs.kinetic_naive = 0.5 * sum_d2 * inv_Nt * inv_eta * inv_eta;
    obs.kinetic = 0.5 * inv_eta - obs.kinetic_naive;
    obs.energy = obs.kinetic + 0.5 * obs.y2;
    /* Estimatore viriale per il potenziale armonico: H'=y^2. */
    obs.energy_virial = obs.y2;
    return obs;
}

/* Correlatori non connessi, mediati sulle traslazioni del reticolo.
   La sottrazione del termine disconnesso si fa nell'analisi statistica. */
int path_correlators(const TimeLattice *lattice, int lag, double out[4])
{
    int Nt = lattice->Nt;
    if (!out || lag < 0 || lag >= Nt) return 0;

    double c1 = 0.0, c2 = 0.0, c3 = 0.0, cA = 0.0;
    int j = lag;

    for (int i = 0; i < Nt; ++i) {
        double a = lattice->y[i], b = lattice->y[j];
        double a2 = a*a, b2 = b*b;
        double a3 = a2*a, b3 = b2*b;
        c1 += a*b;
        c2 += a2*b2;
        c3 += a3*b3;
        cA += (a3 - 1.5*a) * (b3 - 1.5*b);
        j = lattice->right[j];
    }

    out[0] = c1 / Nt;
    out[1] = c2 / Nt;
    out[2] = c3 / Nt;
    out[3] = cA / Nt;
    return 1;
}
