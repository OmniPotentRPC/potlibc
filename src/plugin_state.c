/* SPDX-FileCopyrightText: 2026 Rohit Goswami
 * SPDX-License-Identifier: BSD-3-Clause
 */
#define _GNU_SOURCE
#include <dlfcn.h>
#include <link.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <sys/mman.h>
#include <unistd.h>

/*
 * A few surfaces hold megabytes of static work arrays, up to 130 MB, and a pass
 * writes little of them. For such a region the snapshot is a file that is mapped
 * in its place, so a restore drops the pages that the pass wrote and copies
 * nothing else. SNAPSHOT is null for it. Copying a smaller region costs less
 * than the page faults.
 */
enum { MAPPED_SIZE = 1 << 22 };

struct state_region {
    unsigned char *address;
    unsigned char *snapshot;
    size_t size;
};

typedef void (*stop_handler_fn)(void *, bool discontinuous);

/*
 * The host sets the handler before it initializes the plugin, so the state
 * snapshot always holds it.
 */
static stop_handler_fn stop_handler;
static void *stop_data;

static struct state_region *regions;
static size_t region_count;

/*
 * A plugin can hold two copies of a surface. A pass through one copy leaves the
 * static storage of the other alone, so each copy has its own list of what to
 * restore. surface_copies.ld sets the bounds of that storage. Both lists point
 * into the snapshots of the regions.
 */
#define COPY_BOUND extern unsigned char __attribute__((weak, visibility("hidden")))
COPY_BOUND potlibc_first_data[], potlibc_first_data_end[];
COPY_BOUND potlibc_second_data[], potlibc_second_data_end[];
COPY_BOUND potlibc_first_bss[], potlibc_first_bss_end[];
COPY_BOUND potlibc_second_bss[], potlibc_second_bss_end[];

static struct state_region *copy_regions[2];
static size_t copy_region_count[2];

static int locate_regions(struct dl_phdr_info *info, size_t size, void *data)
{
    const uintptr_t base = *(const uintptr_t *)data;
    const uintptr_t page = (uintptr_t)sysconf(_SC_PAGESIZE);
    uintptr_t relro_start = 0;
    uintptr_t relro_end = 0;
    (void)size;
    if ((uintptr_t)info->dlpi_addr != base) {
        return 0;
    }
    for (size_t index = 0; index < info->dlpi_phnum; ++index) {
        const ElfW(Phdr) *header = &info->dlpi_phdr[index];
        if (header->p_type == PT_GNU_RELRO) {
            relro_start =
                (info->dlpi_addr + header->p_vaddr) & ~(page - 1);
            relro_end =
                (info->dlpi_addr + header->p_vaddr + header->p_memsz +
                 page - 1) &
                ~(page - 1);
        }
    }
    for (size_t index = 0; index < info->dlpi_phnum; ++index) {
        const ElfW(Phdr) *header = &info->dlpi_phdr[index];
        if (header->p_type == PT_LOAD && (header->p_flags & PF_W) != 0) {
            const uintptr_t start = info->dlpi_addr + header->p_vaddr;
            const uintptr_t end = start + header->p_memsz;
            if (relro_start >= end || relro_end <= start) {
                ++region_count;
            } else {
                region_count += start < relro_start ? 1 : 0;
                region_count += relro_end < end ? 1 : 0;
            }
        }
    }
    /* The mapped pages of a region leave a part before and a part after them. */
    regions = calloc(3 * region_count, sizeof(*regions));
    if (regions == NULL) {
        region_count = 0;
        return 1;
    }
    size_t target = 0;
    for (size_t index = 0; index < info->dlpi_phnum; ++index) {
        const ElfW(Phdr) *header = &info->dlpi_phdr[index];
        if (header->p_type != PT_LOAD || (header->p_flags & PF_W) == 0) {
            continue;
        }
        const uintptr_t start = info->dlpi_addr + header->p_vaddr;
        const uintptr_t end = start + header->p_memsz;
        const bool overlaps = relro_start < end && relro_end > start;
        const uintptr_t starts[2] = {start, relro_end};
        const uintptr_t ends[2] = {overlaps ? relro_start : end, end};
        for (size_t part = 0; part < 2; ++part) {
            if (starts[part] >= ends[part] ||
                (part == 1 && !overlaps)) {
                continue;
            }
            uintptr_t first = starts[part];
            uintptr_t last = first;
            if (ends[part] - starts[part] >= MAPPED_SIZE) {
                first = (starts[part] + page - 1) & ~(page - 1);
                last = ends[part] & ~(page - 1);
            }
            const uintptr_t edges[4] = {starts[part], first, last, ends[part]};
            for (size_t piece = 0; piece < 3; ++piece) {
                if (edges[piece] == edges[piece + 1]) {
                    continue;
                }
                regions[target].address = (unsigned char *)edges[piece];
                regions[target].size =
                    (size_t)(edges[piece + 1] - edges[piece]);
                if (piece != 1) {
                    regions[target].snapshot = malloc(regions[target].size);
                    if (regions[target].snapshot == NULL) {
                        abort();
                    }
                }
                ++target;
            }
        }
    }
    region_count = target;
    return 1;
}

static void map_snapshot(const struct state_region *region)
{
    const int file = memfd_create("potlibc-state", MFD_CLOEXEC);
    size_t written = 0;
    if (file < 0) {
        abort();
    }
    while (written < region->size) {
        const ssize_t count = write(file, region->address + written,
                                    region->size - written);
        if (count <= 0) {
            abort();
        }
        written += (size_t)count;
    }
    if (mmap(region->address, region->size, PROT_READ | PROT_WRITE,
             MAP_PRIVATE | MAP_FIXED, file, 0) == MAP_FAILED) {
        abort();
    }
    close(file);
}

static void restore(const struct state_region *saved, size_t count)
{
    for (size_t index = 0; index < count; ++index) {
        if (saved[index].snapshot != NULL) {
            memcpy(saved[index].address, saved[index].snapshot,
                   saved[index].size);
        } else if (madvise(saved[index].address, saved[index].size,
                           MADV_DONTNEED) != 0) {
            abort();
        }
    }
}

void potlibc_state_restore(void)
{
    restore(regions, region_count);
}

void potlibc_state_restore_copy(int copy)
{
    restore(copy_regions[copy], copy_region_count[copy]);
}

static void append(struct state_region *list, size_t *count,
                   const struct state_region *region, unsigned char *start,
                   unsigned char *end)
{
    if (start < end) {
        list[*count].address = start;
        list[*count].snapshot =
            region->snapshot == NULL
                ? NULL
                : region->snapshot + (start - region->address);
        list[*count].size = (size_t)(end - start);
        ++*count;
    }
}

/* Restore for a copy everything except the storage of the other copy. */
static void exclude(int copy, unsigned char *const bounds[4])
{
    copy_regions[copy] =
        calloc(region_count + 2, sizeof(*copy_regions[copy]));
    if (copy_regions[copy] == NULL) {
        abort();
    }
    for (size_t index = 0; index < region_count; ++index) {
        const struct state_region *region = &regions[index];
        unsigned char *start = region->address;
        unsigned char *end = start + region->size;
        /* Dropping pages that the pass did not write costs nothing. */
        for (size_t part = 0; region->snapshot != NULL && part < 4;
             part += 2) {
            if (bounds[part] >= start && bounds[part + 1] <= end) {
                append(copy_regions[copy], &copy_region_count[copy], region,
                       start, bounds[part]);
                start = bounds[part + 1];
            }
        }
        append(copy_regions[copy], &copy_region_count[copy], region, start,
               end);
    }
}

/*
 * The snapshot covers the variables of this file too, so they get their values
 * before it is taken.
 */
void potlibc_state_checkpoint(void)
{
    unsigned char *const first[4] = {
        potlibc_first_data, potlibc_first_data_end,
        potlibc_first_bss, potlibc_first_bss_end,
    };
    unsigned char *const second[4] = {
        potlibc_second_data, potlibc_second_data_end,
        potlibc_second_bss, potlibc_second_bss_end,
    };
    Dl_info info;
    uintptr_t base;
    if (dladdr((void *)&potlibc_state_checkpoint, &info) == 0) {
        abort();
    }
    base = (uintptr_t)info.dli_fbase;
    dl_iterate_phdr(locate_regions, &base);
    if (regions == NULL || region_count == 0) {
        abort();
    }
    exclude(0, second);
    exclude(1, first);
    for (size_t index = 0; index < region_count; ++index) {
        if (regions[index].snapshot != NULL) {
            memcpy(regions[index].snapshot, regions[index].address,
                   regions[index].size);
        } else {
            map_snapshot(&regions[index]);
        }
    }
}

void potlibc_state_release(void)
{
    for (size_t index = 0; index < region_count; ++index) {
        free(regions[index].snapshot);
    }
    free(regions);
    free(copy_regions[0]);
    free(copy_regions[1]);
}

void potlibc_state_on_stop(stop_handler_fn handler, void *data)
{
    stop_handler = handler;
    stop_data = data;
}

static _Noreturn void leave_surface(bool discontinuous)
{
    if (stop_handler != NULL) {
        stop_handler(stop_data, discontinuous);
    }
    abort();
}

static _Noreturn void stop_surface(void)
{
    leave_surface(false);
}

/*
 * The generator adds CALL POTLIBC_DISCONTINUOUS() to a deposited source where
 * its energy has two different limits.
 */
_Noreturn void potlibc_discontinuous_(void);
_Noreturn void potlibc_discontinuous_(void)
{
    leave_surface(true);
}

/*
 * gfortran compiles STOP, ERROR STOP, and CALL EXIT to these calls. -Bsymbolic
 * binds the calls of a plugin to the definitions below instead of to
 * libgfortran, so a deposited source cannot end the calling program.
 */
_Noreturn void _gfortran_stop_numeric(int code, bool quiet)
{
    (void)code;
    (void)quiet;
    stop_surface();
}

_Noreturn void _gfortran_stop_string(const char *text, size_t length,
                                     bool quiet)
{
    (void)text;
    (void)length;
    (void)quiet;
    stop_surface();
}

_Noreturn void _gfortran_error_stop_numeric(int code, bool quiet)
{
    (void)code;
    (void)quiet;
    stop_surface();
}

_Noreturn void _gfortran_error_stop_string(const char *text, size_t length,
                                           bool quiet)
{
    (void)text;
    (void)length;
    (void)quiet;
    stop_surface();
}

_Noreturn void _gfortran_exit_i4(int *status)
{
    (void)status;
    stop_surface();
}
