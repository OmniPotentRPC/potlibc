/* SPDX-FileCopyrightText: 2026 Rohit Goswami */
/* SPDX-License-Identifier: BSD-3-Clause */
#ifndef CH52008_UNIT_H
#define CH52008_UNIT_H

/* The reference kernel of ch52008 rounds the unit of its gradient to 0.0201723.
 * potlibc returns the gradient and its derivatives times this factor, which is
 * the ratio of the energy and length units of the source over that number. */
static const double ch52008_unit = 0.03812 * 0.52918 / 0.0201723;

#endif
