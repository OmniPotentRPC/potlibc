#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 Rohit Goswami
# SPDX-License-Identifier: BSD-3-Clause
"""Shapes that probe a surface: ordinary, bound, distant, straight and flat.

A deposited gradient can agree with the energy near the shapes that its author
used and fail elsewhere: beyond a cutoff, in a branch for separated fragments, or
where an angle is straight. The shapes come from a seed, so a check repeats.
"""

from __future__ import annotations

import math
from collections.abc import Callable, Iterator
from random import Random

Vector = list[float]
Shape = list[Vector]
KINDS = ("ordinary", "bound", "distant", "straight", "flat")
_RADII = {0: 1.4, 1: 0.65, 2: 0.6}  # bohr


def _radius(atomic_number: int) -> float:
    if atomic_number in _RADII:
        return _RADII[atomic_number]
    return 1.35 if atomic_number < 11 else 1.95 if atomic_number < 20 else 2.3


def _direction(random: Random) -> Vector:
    vector = [random.gauss(0.0, 1.0) for _ in range(3)]
    norm = math.hypot(*vector)
    return [value / norm for value in vector]


def _rotation(random: Random) -> list[Vector]:
    first = _direction(random)
    other = _direction(random)
    overlap = sum(a * b for a, b in zip(first, other))
    second = [b - overlap * a for a, b in zip(first, other)]
    norm = math.hypot(*second)
    second = [value / norm for value in second]
    third = [
        first[1] * second[2] - first[2] * second[1],
        first[2] * second[0] - first[0] * second[2],
        first[0] * second[1] - first[1] * second[0],
    ]
    return [first, second, third]


def _turn(shape: Shape, rotation: list[Vector]) -> Shape:
    return [
        [sum(r * v for r, v in zip(row, atom)) for row in rotation]
        for atom in shape
    ]


def _shake(shape: Shape, width: float, random: Random) -> Shape:
    return [[value + random.gauss(0.0, width) for value in atom] for atom in shape]


def _grow(numbers: list[int], random: Random, low: float, high: float) -> Shape:
    """Attach atom after atom at a bond length, heavy atoms first."""
    order = sorted(
        range(len(numbers)), key=lambda atom: (numbers[atom] == 1, random.random())
    )
    shape: Shape = [[0.0] * 3 for _ in numbers]
    placed = [order[0]]
    for atom in order[1:]:
        heavy = [other for other in placed if numbers[other] != 1] or placed
        for attempt in range(400):
            anchor = random.choice(heavy if random.random() < 0.85 else placed)
            length = (
                _radius(numbers[atom]) + _radius(numbers[anchor])
            ) * random.uniform(low, high)
            position = [
                base + length * step
                for base, step in zip(shape[anchor], _direction(random))
            ]
            closest = 1.2 if attempt < 200 else 0.8
            if all(
                math.dist(position, shape[other])
                > closest * (_radius(numbers[atom]) + _radius(numbers[other]))
                for other in placed
                if other != anchor
            ):
                break
        shape[atom] = position
        placed.append(atom)
    return shape


def _relax(
    shape: Shape, forces: Callable[[Shape], tuple[float, Shape] | None]
) -> Shape | None:
    """Go some steps downhill, to a shape that the surface binds."""
    state = forces(shape)
    if state is None:
        return None
    step = 1.0
    for _ in range(60):
        energy, force = state
        largest = max(abs(value) for atom in force for value in atom)
        if largest < 1e-5 or step < 1e-5:
            break
        scale = min(2.0 * step, 0.15 / largest)
        trial = [
            [x + scale * f for x, f in zip(*atoms)] for atoms in zip(shape, force)
        ]
        trial_state = forces(trial)
        if trial_state is not None and trial_state[0] < energy:
            shape, state, step = trial, trial_state, min(1.3 * step, 20.0)
        else:
            step = 0.5 * min(step, 0.075 / largest)
    return shape


def _straight(numbers: list[int], random: Random, index: int) -> Shape:
    order = random.sample(range(len(numbers)), len(numbers))
    places = {order[0]: 0.0}
    for atom, previous in zip(order[1:], order):
        places[atom] = places[previous] + (
            _radius(numbers[atom]) + _radius(numbers[previous])
        ) * random.uniform(0.8, 2.5)
    axis = _direction(random)
    if index % 2:
        axis = [float(component == index % 3) for component in range(3)]
    return [
        [places[atom] * component for component in axis]
        for atom in range(len(numbers))
    ]


def _straighten(shape: Shape, numbers: list[int], random: Random) -> Shape:
    """Put three atoms of a shape on one line."""
    left, middle, right = random.sample(range(len(shape)), 3)
    length = math.dist(shape[left], shape[middle])
    if length < 1e-9:
        return shape
    along = [(b - a) / length for a, b in zip(shape[left], shape[middle])]
    reach = (
        _radius(numbers[middle]) + _radius(numbers[right])
    ) * random.uniform(0.9, 2.0)
    shape = [list(atom) for atom in shape]
    shape[right] = [m + reach * a for m, a in zip(shape[middle], along)]
    return shape


def probe_shapes(
    numbers: list[int],
    reference: Shape | None = None,
    forces: Callable[[Shape], tuple[float, Shape] | None] | None = None,
    *,
    scale: float = 1.0,
    seed: int = 0,
) -> dict[str, list[Shape]]:
    """Return shapes in bohr for each kind; ``scale`` multiplies their number."""
    random = Random(seed)
    shapes: dict[str, list[Shape]] = {kind: [] for kind in KINDS}

    def times(count: int) -> range:
        return range(max(2, round(count * scale)))

    for _ in times(30):
        shapes["ordinary"].append(
            _turn(_grow(numbers, random, 0.7, 2.2), _rotation(random))
        )
    for _ in times(10):
        shape: Shape | None = _grow(numbers, random, 0.9, 1.2)
        if forces is not None and shape is not None:
            shape = _relax(shape, forces)
        if shape is None:
            continue
        shapes["bound"].append(shape)
        shapes["bound"] += [_shake(shape, width, random) for width in (0.03, 0.3)]
    if reference is not None and any(any(atom) for atom in reference):
        shapes["bound"].append(reference)
        shapes["bound"] += [
            _shake(reference, width, random) for width in (0.01, 0.1, 0.3, 0.5)
        ]
    if len(numbers) == 1:
        return shapes
    bases = shapes["bound"] + shapes["ordinary"]
    for _ in times(36):
        shape = [list(atom) for atom in random.choice(bases)]
        size = 1
        if len(numbers) > 3 and random.random() < 0.5:
            size = random.randrange(1, len(numbers))
        distance = random.choice([4, 8, 12, 20, 35, 60])
        away = _direction(random)
        for atom in random.sample(range(len(numbers)), size):
            shape[atom] = [x + distance * u for x, u in zip(shape[atom], away)]
        shapes["distant"].append(shape)
    for _ in times(4):
        factor = random.choice([4, 10, 30])
        shapes["distant"].append(
            [
                [factor * value for value in atom]
                for atom in _grow(numbers, random, 0.9, 1.35)
            ]
        )
    for index in times(30):
        shapes["straight"].append(_straight(numbers, random, index))
    if len(numbers) > 3:
        for _ in times(20):
            shapes["straight"].append(
                _straighten(random.choice(bases), numbers, random)
            )
        for index in times(16):
            shape = [list(atom) for atom in random.choice(bases)]
            center = sum(atom[index % 3] for atom in shape) / len(shape)
            for atom in shape:
                atom[index % 3] = center
            if index % 2:
                shape = _turn(shape, _rotation(random))
            shapes["flat"].append(shape)
    return shapes


def random_shapes(
    numbers: list[int], bound: list[Shape], count: int, seed: int = 0
) -> Iterator[Shape]:
    """Yield many shapes over all distances, for a term with a short range."""
    random = Random(seed)

    def spread(low: float, high: float) -> float:
        return math.exp(random.uniform(math.log(low), math.log(high)))

    for _ in range(count):
        kind = random.random()
        if kind < 0.45:
            stretch = 2.2 if kind < 0.25 else random.uniform(2.2, 8.0)
            yield _grow(numbers, random, 0.7, stretch)
        elif kind < 0.70 and bound:
            yield _shake(random.choice(bound), spread(0.01, 0.8), random)
        elif kind < 0.93:
            shape = _grow(numbers, random, 0.8, 1.6)
            if bound and random.random() < 0.5:
                shape = [list(atom) for atom in random.choice(bound)]
            distance = spread(1.5, 60.0)
            away = _direction(random)
            size = random.randrange(1, max(2, len(numbers)))
            for atom in random.sample(range(len(numbers)), size):
                shape[atom] = [x + distance * u for x, u in zip(shape[atom], away)]
            yield shape
        else:
            yield _shake(_straight(numbers, random, 0), spread(3e-3, 0.5), random)
