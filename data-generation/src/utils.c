// Funzioni comuni di supporto alle simulazioni.
#include <ctype.h>
#include <errno.h>
#include <inttypes.h>
#include <math.h>
#include <stdlib.h>
#include <sys/stat.h>
#include "utils.h"

int create_directory_if_needed(const char *path)
{
    if (!path || !*path) {
        errno = EINVAL;
        return 0;
    }

    /* mkdir è sicuro anche se più processi tentano di creare la
       stessa cartella contemporaneamente. */
    if (mkdir(path, 0755) == 0)
        return 1;

    if (errno != EEXIST)
        return 0;

    /* EEXIST non basta: il percorso potrebbe essere un file. */
    struct stat st;
    if (stat(path, &st) != 0)
        return 0;
    if (!S_ISDIR(st.st_mode)) {
        errno = ENOTDIR;
        return 0;
    }
    return 1;
}

int parse_uint64(const char *text, uint64_t *value)
{
    if (!text || !value || !*text)
        return 0;

    /* Accetto solo cifre decimali, senza segni o spazi. */
    for (const char *p = text; *p; ++p)
        if (*p < '0' || *p > '9') return 0;

    char *end;
    errno = 0;
    uintmax_t n = strtoumax(text, &end, 10);
    if (errno || *end != '\0' || n > UINT64_MAX)
        return 0;
    *value = (uint64_t)n;
    return 1;
}

int parse_double(const char *text, double *value)
{
    if (!text || !value || !*text ||
        isspace((unsigned char)*text))
        return 0;

    char *end;
    errno = 0;
    double x = strtod(text, &end);
    if (errno || end == text || *end != '\0' || !isfinite(x))
        return 0;
    *value = x;
    return 1;
}

int make_run_path(char *out, size_t capacity, const char *folder,
                  int Nt, double beta_hw, uint64_t seed)
{
    if (!out || !capacity || !folder || !*folder || Nt < 2 ||
        !isfinite(beta_hw) || beta_hw <= 0.0) {
        errno = EINVAL;
        return 0;
    }

    /* beta_hw = beta*hbar*omega, eta = beta_hw/Nt.
       17 cifre significative preservano il parametro double. */
    int count = snprintf(out, capacity,
                         "%s/Nt%d_beta_hw%.17g_seed%" PRIu64 ".txt",
                         folder, Nt, beta_hw, seed);
    if (count < 0 || (size_t)count >= capacity) {
        out[0] = '\0';
        errno = ENAMETOOLONG;
        return 0;
    }
    return 1;
}

FILE *open_output_file(const char *path)
{
    if (!path || !*path) {
        errno = EINVAL;
        return NULL;
    }
    /* Apertura esclusiva: evita sovrascritture anche in parallelo. */
    return fopen(path, "wx");
}

int close_output_file(FILE *fp)
{
    if (!fp) {
        errno = EINVAL;
        return 0;
    }

    /* Chiudo sempre lo stream, anche se fflush fallisce. */
    int saved_error = 0;
    errno = 0;
    if (fflush(fp) != 0) saved_error = errno ? errno : EIO;
    errno = 0;
    if (fclose(fp) != 0 && !saved_error)
        saved_error = errno ? errno : EIO;

    if (saved_error) {
        errno = saved_error;
        return 0;
    }
    return 1;
}
