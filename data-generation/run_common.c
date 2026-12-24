// Gestione delle quattro simulazioni, senza duplicare il ciclo Monte Carlo.
#define _POSIX_C_SOURCE 200809L
#include <inttypes.h>
#include <limits.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include "geometry.h"
#include "paths.h"
#include "random.h"
#include "utils.h"
#include "run_common.h"

#define PATH_SIZE 512

static double elapsed(struct timespec start, struct timespec end)
{
    return (double)(end.tv_sec - start.tv_sec) +
           1e-9 * (double)(end.tv_nsec - start.tv_nsec);
}

/* Tre separazioni euclidee rappresentative, senza duplicati. */
static int pilot_lags(int Nt, int lags[3])
{
    int candidates[3] = {0, Nt/8, Nt >= 4 ? Nt/4 - 1 : 0};
    int count = 0;
    for (int i = 0; i < 3; ++i) {
        int duplicate = 0;
        for (int j = 0; j < count; ++j)
            if (lags[j] == candidates[i]) duplicate = 1;
        if (!duplicate) lags[count++] = candidates[i];
    }
    return count;
}

static int save_measurement(FILE *fp, RunMode mode, uint64_t step,
                            const TimeLattice *lat, const PathParameters *p,
                            int max_lag)
{
    if (mode == TAU_SPECTRUM) {
        /* Studio preliminare: medie sul reticolo dei primi tre momenti.
           A = y3 - (3/2)y si costruisce in Python; nessuna energia. */
        double y = 0.0, y2 = 0.0, y3 = 0.0;
        for (int i = 0; i < lat->Nt; ++i) {
            double a = lat->y[i], a2 = a*a;
            y += a;
            y2 += a2;
            y3 += a2*a;
        }
        double inv_Nt = 1.0 / lat->Nt;
        if (fprintf(fp, "%" PRIu64 "\t%.12f\t%.12f\t%.12f",
                    step, y*inv_Nt, y2*inv_Nt, y3*inv_Nt) < 0)
            return 0;
        int lags[3];
        int count = pilot_lags(lat->Nt, lags);
        for (int j = 0; j < count; ++j) {
            double corr[4];
            if (!path_correlators(lat, lags[j], corr) ||
                fprintf(fp, "\t%.12f\t%.12f\t%.12f\t%.12f",
                        corr[0], corr[1], corr[2], corr[3]) < 0)
                return 0;
        }
        return fputc('\n', fp) != EOF;
    }
    if (mode != SPECTRUM) {
        /* Salvo solo le osservabili primarie; le energie derivate
           si costruiscono in data-analysis. */
        PathObservables obs = measure_observables(lat, p);
        return fprintf(fp, "%" PRIu64 "\t%.12f\t%.12f\t%.12f\n",
                       step, obs.y, obs.y2, obs.kinetic_naive) >= 0;
    }

    /* Per lo spettro serve soltanto y2, oltre ai correlatori. */
    double y2 = 0.0;
    for (int i = 0; i < lat->Nt; ++i)
        y2 += lat->y[i] * lat->y[i];
    y2 /= lat->Nt;

    /* Una riga per configurazione, come nel formato di Bonati.
       Le colonne dei correlatori sono raggruppate per lag crescente. */
    if (fprintf(fp, "%" PRIu64 "\t%.12f", step, y2) < 0)
        return 0;
    for (int lag = 0; lag <= max_lag; ++lag) {
        double corr[4];
        if (!path_correlators(lat, lag, corr) ||
            fprintf(fp, "\t%.12f\t%.12f\t%.12f\t%.12f",
                    corr[0], corr[1], corr[2], corr[3]) < 0)
            return 0;
    }
    return fputc('\n', fp) != EOF;
}

static int write_columns(FILE *fp, RunMode mode, int max_lag, int Nt)
{
    if (mode == TAU_SPECTRUM) {
        if (fprintf(fp, "# step\ty\ty2\ty3") < 0) return 0;
        int lags[3];
        int count = pilot_lags(Nt, lags);
        for (int j = 0; j < count; ++j) {
            int lag = lags[j];
            if (fprintf(fp, "\tG_y_%d\tG_y2_%d\tG_y3_%d\tG_A_%d",
                        lag, lag, lag, lag) < 0) return 0;
        }
        return fputc('\n', fp) != EOF;
    }
    if (mode != SPECTRUM)
        return fprintf(fp, "# step\ty\ty2\tK_naive\n") >= 0;

    if (fprintf(fp, "# step\ty2") < 0)
        return 0;
    for (int lag = 0; lag <= max_lag; ++lag) {
        if (fprintf(fp, "\tG_y_%d\tG_y2_%d\tG_y3_%d\tG_A_%d",
                    lag, lag, lag, lag) < 0)
            return 0;
    }
    return fputc('\n', fp) != EOF;
}

int run_simulation(int argc, char **argv, RunMode mode)
{
    const int pilot = mode == TAU_THERMODYNAMICS || mode == TAU_SPECTRUM;
    const int spectrum = mode == SPECTRUM || mode == TAU_SPECTRUM;
    const double beta_hw = spectrum ? 10.0 : 5.0;
    const char *study = spectrum ? "spectrum" : "thermodynamics";
    const char *root = pilot ? "../results/results-tau-exp" :
                       spectrum ? "../results/results-spectrum" :
                                  "../results/results-thermodynamics";

    if (argc < 2 || argc > (mode == SPECTRUM ? 7 : 6)) {
        fprintf(stderr, "Uso: %s Nt [T [Nth|auto [save_every [seed%s]]]]\n",
                argv[0], mode == SPECTRUM ? " [max_lag|auto]" : "");
        return EXIT_FAILURE;
    }
    uint64_t n, T = mode == TAU_SPECTRUM ? UINT64_C(1000000) :
                    pilot ? UINT64_C(10000000) : UINT64_C(500000000);
    if (!parse_uint64(argv[1], &n) || n < 2 || n > INT_MAX) {
        fprintf(stderr, "Nt non valido\n");
        return EXIT_FAILURE;
    }
    int Nt = (int)n;
    uint64_t cycle = (1 + MICRO_SWEEPS)*n;
    /* Mantengo la scelta di termalizzazione del codice originale, ancora
       da verificare. Nei programmi tau_exp non scarto alcun aggiornamento
       per default. T include la termalizzazione. */
    uint64_t Nth = pilot ? 0 : UINT64_C(40000)/n;
    /* Intervalli preliminari in funzione di eta: da verificare sulle ACF. */
    uint64_t stride = 10;
    if (mode == TAU_SPECTRUM) stride = 1;
    else if (pilot) {
        if (n <= 2*beta_hw) stride = 1;
        else if (n <= 4*beta_hw) stride = 3;
        else if (n <= 6*beta_hw) stride = 5;
    }
    uint64_t seed = mode == TAU_SPECTRUM ? UINT64_C(32000000) + n :
                    UINT64_C(700000) + UINT64_C(10000000)*(unsigned)mode + n;
    /* Bonati include i lag 0,...,floor(Nt/4)-1; per Nt<4 salvo il lag 0. */
    uint64_t max_lag = n >= 4 ? n/4 - 1 : 0;
    /* In produzione tutti i lag; nel pilot solo tre lag rappresentativi. */
    const int correlators = mode == SPECTRUM;
    if ((argc >= 3 && !parse_uint64(argv[2], &T)) ||
        (argc >= 4 && strcmp(argv[3], "auto") && !parse_uint64(argv[3], &Nth)) ||
        (argc >= 6 && !parse_uint64(argv[5], &seed))) {
        fprintf(stderr, "Argomenti numerici non validi\n");
        return EXIT_FAILURE;
    }
    if (argc >= 5 && !parse_uint64(argv[4], &stride)) {
        fprintf(stderr, "Intervallo di salvataggio non valido (espresso in cicli completi)\n");
        return EXIT_FAILURE;
    }
    if (argc >= 7) {
        if (strcmp(argv[6], "auto") && !parse_uint64(argv[6], &max_lag)) {
            fprintf(stderr, "Lag non valido\n");
            return EXIT_FAILURE;
        }
    }
    if (!stride || T == UINT64_MAX || T <= Nth || T-Nth < stride ||
        seed > UINT64_MAX/2 || max_lag >= n) {
        fprintf(stderr, "Parametri non validi: verificare T, Nth, stride, seed e lag\n");
        return EXIT_FAILURE;
    }

    PathParameters p;
    TimeLattice lat;
    if (!path_parameters_init(&p, beta_hw/Nt) || !create_time_lattice(&lat, Nt)) {
        fprintf(stderr, "Inizializzazione fallita\n");
        return EXIT_FAILURE;
    }
    random_generator_init(seed, seed);

    int status = EXIT_FAILURE;
    FILE *fp = NULL;
    char study_folder[PATH_SIZE], folder[PATH_SIZE], path[PATH_SIZE];
    int written = snprintf(study_folder, sizeof study_folder, "%s%s%s",
                           root, pilot ? "/" : "", pilot ? study : "");
    if (written < 0 || (size_t)written >= sizeof study_folder) goto cleanup;
    written = snprintf(folder, sizeof folder, "%s/Nt%d_beta_hw%.17g",
                       study_folder, Nt, beta_hw);
    if (written < 0 || (size_t)written >= sizeof folder) goto cleanup;

    if (!create_directory_if_needed("../results") ||
        !create_directory_if_needed(root) ||
        !create_directory_if_needed(study_folder) ||
        !create_directory_if_needed(folder) ||
        !make_run_path(path, sizeof path, folder, Nt, beta_hw, seed)) {
        perror("Preparazione cartelle risultati");
        goto cleanup;
    }

    fp = open_output_file(path);
    if (!fp) { perror(path); goto cleanup; }
    if (setvbuf(fp, NULL, _IOFBF, 1 << 20) != 0)
        fprintf(stderr, "Avviso: buffer di output standard\n");

    if (fprintf(fp, "# Nt=%d beta_hw=%.17g eta=%.17g seed=%" PRIu64
                    " total_updates=%" PRIu64 " Nth=%" PRIu64 " save_every=%" PRIu64
                    " update_unit=cycle local_updates_per_cycle=%" PRIu64 " micro_sweeps=%d"
                    " max_lag=%d data_layout=%s\n",
                Nt, beta_hw, p.eta, seed, T, Nth, stride,
                cycle, MICRO_SWEEPS,
                spectrum ? (int)max_lag : 0,
                mode == TAU_SPECTRUM ? "spectrum_pilot_correlators_v2" :
                correlators ? "wide_correlators_v1" : "thermo_primary_v1") < 0 ||
        !write_columns(fp, mode, (int)max_lag, Nt)) {
        perror("header");
        goto cleanup;
    }

    struct timespec start, now;
    if (clock_gettime(CLOCK_MONOTONIC, &start) != 0) { perror("clock"); goto cleanup; }
    clock_t cpu_start = clock();
    uint64_t measures = 0;
    const uint64_t progress_every = T/100 + (T%100 != 0);
    fprintf(stderr, "[START] Nt=%d beta_hw=%g T=%" PRIu64 " Nth=%" PRIu64
            " stride=%" PRIu64 " seed=%" PRIu64 " unit=cycle\n",
            Nt, beta_hw, T, Nth, stride, seed);
    fflush(stderr);

    for (uint64_t step = 1; step <= T; ++step) {
        lattice_sweep(&lat, &p);

        /* Si salva dopo la termalizzazione: Nth+stride, Nth+2*stride, ... */
        if (step > Nth && (step-Nth)%stride == 0) {
            if (!save_measurement(fp, mode, step, &lat, &p, (int)max_lag)) {
                perror("Scrittura misure");
                goto cleanup;
            }
            ++measures;
        }
        if (step % progress_every == 0 || step == T) {
            if (clock_gettime(CLOCK_MONOTONIC, &now) != 0) { perror("clock"); goto cleanup; }
            fprintf(stderr, "[PROGRESS] %.1f%% (%" PRIu64 "/%" PRIu64 ") wall=%.1f s\n",
                    100.0*(double)step/(double)T, step, T, elapsed(start, now));
            fflush(stderr);
        }
    }

    if (fflush(fp) != 0) { perror("flush"); goto cleanup; }
    if (clock_gettime(CLOCK_MONOTONIC, &now) != 0) { perror("clock"); goto cleanup; }
    double cpu = (double)(clock()-cpu_start)/CLOCKS_PER_SEC;
    double wall = elapsed(start, now);
    if (fprintf(fp, "# measurements=%" PRIu64 " cpu_seconds=%.9f wall_seconds=%.9f completed=1\n",
                measures, cpu, wall) < 0) { perror("footer"); goto cleanup; }

    if (!close_output_file(fp)) { fp = NULL; perror("close"); goto cleanup; }
    fp = NULL;
    fprintf(stderr, "[COMPLETED] measurements=%" PRIu64 " wall=%.3f s\n", measures, wall);
    printf("%s\n", path);
    status = EXIT_SUCCESS;

cleanup:
    if (fp && !close_output_file(fp)) perror("close");
    free_lattice(&lat);
    return status;
}
