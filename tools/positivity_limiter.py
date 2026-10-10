"""Positivity-preserving timestep selection for explicit Euler updates."""

from __future__ import annotations

from collections.abc import Iterable

import numpy as np


StateSourceGroup = tuple[str, np.ndarray, np.ndarray, np.ndarray | None]


def positivity_preserving_timestep(
    requested_timestep: float,
    groups: Iterable[StateSourceGroup],
    *,
    safety_factor: float = 0.95,
) -> float:
    """Return an Euler substep that cannot take an active state below zero.

    ``groups`` contains ``(name, state, source, mask)`` tuples. The optional
    mask has the state array's trailing spatial shape; a leading tracer axis is
    broadcast automatically.
    """
    if requested_timestep <= 0.0:
        raise ValueError("requested_timestep must be positive")
    if not 0.0 < safety_factor < 1.0:
        raise ValueError("safety_factor must lie strictly between zero and one")

    exhaustion_time = np.inf
    limiting_location = ""
    for name, state, source, mask in groups:
        state = np.asarray(state)
        source = np.asarray(source)
        if state.shape != source.shape:
            raise ValueError(f"{name}: state and source shapes differ")
        if state.size == 0:
            continue

        if mask is None:
            active = np.ones(state.shape, dtype=bool)
        else:
            mask = np.asarray(mask, dtype=bool)
            if mask.shape == state.shape:
                active = mask
            elif state.ndim == mask.ndim + 1 and mask.shape == state.shape[1:]:
                active = np.broadcast_to(mask, state.shape)
            else:
                raise ValueError(f"{name}: mask shape does not match state shape")

        if not np.isfinite(state[active]).all():
            raise RuntimeError(f"{name}: state contains a non-finite value")
        if not np.isfinite(source[active]).all():
            raise RuntimeError(f"{name}: source contains a non-finite value")
        if np.any(state[active] < 0.0):
            index = tuple(np.argwhere(active & (state < 0.0))[0])
            raise RuntimeError(f"{name}{index}: state is already negative")

        draining = active & (source < 0.0)
        if not np.any(draining):
            continue
        ratios = state[draining] / -source[draining]
        local_index = int(np.argmin(ratios))
        local_time = float(ratios[local_index])
        if local_time < exhaustion_time:
            exhaustion_time = local_time
            limiting_location = f"{name}{tuple(np.argwhere(draining)[local_index])}"

    if exhaustion_time > requested_timestep:
        return requested_timestep

    timestep = safety_factor * exhaustion_time
    if timestep <= 0.0:
        raise RuntimeError(
            f"{limiting_location}: a negative source acts on an empty state"
        )
    return timestep
