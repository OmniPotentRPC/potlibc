/* SPDX-FileCopyrightText: 2026 Rohit Goswami
 * SPDX-License-Identifier: BSD-3-Clause
 *
 * Collect the static storage of the two copies of a surface, so that
 * plugin_state.c can leave out the copy that a pass does not enter. The script
 * adds to the default one of the linker. Without a match the sections are empty
 * and every restore covers both copies.
 */
SECTIONS
{
  .data.first : { potlibc_first_data = .; *-surface.f90.o(.data .data.*) potlibc_first_data_end = .; }
  .data.second : { potlibc_second_data = .; *-utility.f90.o(.data .data.*) potlibc_second_data_end = .; }
}
INSERT AFTER .data;
SECTIONS
{
  .bss.first (NOLOAD) : { potlibc_first_bss = .; *-surface.f90.o(.bss .bss.* COMMON) potlibc_first_bss_end = .; }
  .bss.second (NOLOAD) : { potlibc_second_bss = .; *-utility.f90.o(.bss .bss.* COMMON) potlibc_second_bss_end = .; }
}
INSERT AFTER .bss;
