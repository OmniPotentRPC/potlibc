/* SPDX-FileCopyrightText: 2026 Rohit Goswami
 * SPDX-License-Identifier: BSD-3-Clause
 *
 * Check that no surface uses memory that it never set.
 *
 * Some deposited sources read a variable before they assign it and rely on
 * memory that happens to be zero. The energy then depends on what ran before
 * it. This test fills the stack and the heap with one pattern, then with
 * another, and requires bit-identical results.
 *
 * Usage: test-unset-memory SURFACE=ATOMS ..., with ATOMS 0 for a fixed-size
 * surface. Each surface runs in its own process, so that one that crashes
 * fails alone.
 */
#include "potlibc.h"

#include <alloca.h>
#include <malloc.h>
#include <math.h>
#include <stddef.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/wait.h>
#include <unistd.h>

enum { PATTERNS = 2, SPACINGS = 3, MAX_ATOMS = 32, STACK_BYTES = 2 << 20 };

typedef struct result {
    potlibc_status status;
    double energy;
    double force[3 * MAX_ATOMS];
} result;

static const int patterns[PATTERNS] = {0x41, 0xff};
static const double spacings[SPACINGS] = {2.4, 3.6, 5.5};

static __attribute__((noinline)) void fill_free_memory(int pattern)
{
    volatile char *stack = alloca(STACK_BYTES);
    memset((char *)stack, pattern, STACK_BYTES);
    __asm__ volatile("" : : "r"(stack) : "memory");
    mallopt(M_PERTURB, pattern);
}

/* Atoms on the corners of stacked cubes, moved slightly off symmetry. */
static void cluster(size_t atoms, double spacing, double *x)
{
    for (size_t atom = 0; atom < atoms; ++atom) {
        const double corner[3] = {
            (double)(atom & 1), (double)(atom >> 1 & 1),
            (double)((atom >> 2 & 1) + 2 * (atom / 8)),
        };
        for (size_t axis = 0; axis < 3; ++axis) {
            x[3 * atom + axis] =
                spacing * (corner[axis] +
                           0.07 * sin(5.0 * (double)atom + (double)axis + 1.0));
        }
    }
}

static int check_surface(const char *surface_id, size_t sized_atoms)
{
    static result results[PATTERNS][SPACINGS];
    for (int p = 0; p < PATTERNS; ++p) {
        potlibc_handle *handle = NULL;
        potlibc_metadata metadata;
        double x[3 * MAX_ATOMS];
        fill_free_memory(patterns[p]);
        const potlibc_status status =
            sized_atoms == 0
                ? potlibc_create(surface_id, &handle)
                : potlibc_create_sized(surface_id, sized_atoms, &handle);
        if (status != POTLIBC_SUCCESS ||
            potlibc_get_metadata(handle, &metadata) != POTLIBC_SUCCESS ||
            metadata.atom_count > MAX_ATOMS) {
            fprintf(stderr, "%s: %s\n", surface_id,
                    potlibc_status_string(status));
            return 1;
        }
        for (int s = 0; s < SPACINGS; ++s) {
            result *out = &results[p][s];
            cluster(metadata.atom_count, spacings[s], x);
            fill_free_memory(patterns[p]);
            out->status =
                potlibc_evaluate(handle, 1, x, &out->energy, out->force);
            if (out->status != POTLIBC_SUCCESS) {
                memset(&out->energy, 0, sizeof(*out) - offsetof(result, energy));
            }
        }
        potlibc_destroy(handle);
    }
    for (int s = 0; s < SPACINGS; ++s) {
        if (memcmp(&results[0][s], &results[1][s], sizeof(result)) != 0) {
            fprintf(stderr, "%s: energy %.17g or %.17g at spacing %g\n",
                    surface_id, results[0][s].energy, results[1][s].energy,
                    spacings[s]);
            return 1;
        }
    }
    return 0;
}

int main(int argc, char **argv)
{
    int failures = 0;
    for (int i = 1; i < argc; ++i) {
        char *separator = strchr(argv[i], '=');
        int status = 0;
        pid_t child;
        if (separator == NULL) return 2;
        *separator = '\0';
        fflush(NULL);
        child = fork();
        if (child < 0) return 2;
        if (child == 0) {
            const int failed =
                check_surface(argv[i], strtoul(separator + 1, NULL, 10));
            fflush(NULL);
            _exit(failed ? 1 : 42);
        }
        if (waitpid(child, &status, 0) != child) return 2;
        if (!WIFEXITED(status) || WEXITSTATUS(status) != 42) {
            fprintf(stderr, "%s: failed\n", argv[i]);
            ++failures;
        }
    }
    if (failures != 0 || argc < 2) return 1;
    printf("%d surfaces give the same bits for any earlier memory contents\n",
           argc - 1);
    return 0;
}
