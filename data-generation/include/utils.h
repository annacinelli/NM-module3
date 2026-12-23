#ifndef UTILS_H
#define UTILS_H

#include <stddef.h>
#include <stdint.h>
#include <stdio.h>

/* Crea una cartella. I genitori devono esistere.
   Restituisce 1 in caso di successo, 0 in caso di errore (errno). */
int create_directory_if_needed(const char *path);

/* Conversioni numeriche rigorose: 1 se valida, 0 altrimenti. */
int parse_uint64(const char *text, uint64_t *value);
int parse_double(const char *text, double *value);

/* Costruisce il percorso del file; restituisce 0 se il nome non entra
   nel buffer o i parametri non sono validi. */
int make_run_path(char *out, size_t capacity, const char *folder,
                  int Nt, double beta_hw, uint64_t seed);

/* Apre un nuovo file di testo: non sovrascrive un file esistente. */
FILE *open_output_file(const char *path);

/* Svuota il buffer e chiude il file. Restituisce 1 se entrambe
   le operazioni riescono, 0 altrimenti (errno). */
int close_output_file(FILE *fp);

#endif
