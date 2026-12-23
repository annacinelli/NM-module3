#define _POSIX_C_SOURCE 200809L
#include <assert.h>
#include <errno.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>
#include "utils.h"

int main(void)
{
    uint64_t n;
    double x;

    assert(parse_uint64("0", &n) && n == 0);
    assert(parse_uint64("18446744073709551615", &n) && n == UINT64_MAX);
    assert(!parse_uint64("18446744073709551616", &n));
    assert(!parse_uint64("-1", &n));
    assert(!parse_uint64(" 12", &n));
    assert(!parse_uint64("12abc", &n));
    assert(!parse_uint64("", &n));

    assert(parse_double("0.05", &x) && x == 0.05);
    assert(parse_double("1e-2", &x) && x == 0.01);
    assert(!parse_double("nan", &x));
    assert(!parse_double("inf", &x));
    assert(!parse_double("1e999", &x));
    assert(!parse_double("1.2abc", &x));
    assert(!parse_double(" 1.2", &x));
    assert(!parse_double("1.2 ", &x));

    char tmp[] = "/tmp/harmonic_utils_XXXXXX";
    assert(mkdtemp(tmp) != NULL);

    char folder[256], path[512], small[4];
    int written = snprintf(folder, sizeof folder, "%s/results", tmp);
    assert(written > 0 && (size_t)written < sizeof folder);
    assert(create_directory_if_needed(folder));
    assert(create_directory_if_needed(folder));

    assert(make_run_path(path, sizeof path, folder, 100, 10.0, 700001));
    assert(strstr(path, "Nt100_beta_hw10_seed700001.txt") != NULL);
    assert(!make_run_path(small, sizeof small, folder, 100, 10.0, 700001));
    assert(!make_run_path(small, sizeof small, folder, 1, 10.0, 1));

    FILE *fp = open_output_file(path);
    assert(fp != NULL);
    assert(fprintf(fp, "test\n") > 0);
    assert(close_output_file(fp));

    /* Non sovrascrivo il file e non lo confondo con una cartella. */
    assert(open_output_file(path) == NULL && errno == EEXIST);
    assert(!create_directory_if_needed(path));
    assert(errno == ENOTDIR);

    fp = fopen(path, "r");
    assert(fp != NULL);
    char line[16];
    assert(fgets(line, sizeof line, fp) != NULL);
    assert(strcmp(line, "test\n") == 0);
    assert(fclose(fp) == 0);

    assert(unlink(path) == 0);
    assert(rmdir(folder) == 0);
    assert(rmdir(tmp) == 0);

    puts("Utils: OK");
    return 0;
}
