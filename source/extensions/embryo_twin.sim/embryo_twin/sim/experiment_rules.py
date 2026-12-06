"""Pure NumPy rules used by the live E015-E019 experiment setups.

Ported from the archived research runners; no Kit or plotting dependencies.
The original six-node GRN and growing-model mechanics are separate.
"""
import numpy as np


def initial_sheet(seed):
    rng = np.random.default_rng(seed)
    x = np.array([[i-5, j-2.5, 0.] for i in range(6) for j in range(6)])
    x[:, :2] += rng.normal(0, .025, (36, 2))
    fixed = np.repeat(np.arange(6) < 2, 6)
    return x, fixed, np.clip(.5 + rng.normal(0, .03, 36), 0, 1)


def graph(x, cutoff=1.2):
    d = np.linalg.norm(x[:, None] - x[None, :], axis=2)
    return (d > 1e-8) & (d <= cutoff)


def attached(graph, fixed):
    result = fixed.copy()
    while True:
        expanded = result | np.any(graph & result[None, :], axis=1)
        if np.array_equal(expanded, result):
            return result
        result = expanded


def regulate(x, d, n, inhibition, dt=.05, uniform=False, steeper=False):
    neighbors = graph(x)
    signal = neighbors @ d / np.maximum(neighbors.sum(axis=1), 1)
    v = np.full_like(d, .7) if uniform else 1 / (1 + np.exp(-np.clip((x[:, 0]+2)/3, -50, 50)))
    half, hill = (.2, 8) if steeper else (.3, 4)
    target = v / (1 + (n/half)**hill) if inhibition else v
    # Both expressions read the previous state, as in the research runners.
    return d + dt*(target-d)/.5, n + dt*(signal-n)/.5


def traction(x, d, guidance):
    if guidance:
        v = 1 / (1 + np.exp(-np.clip((x[:, 0]+2)/3, -50, 50)))
        direction = np.zeros_like(x)
        direction[:, 0] = v*(1-v)/3
    else:
        delta = x[None, :, :] - x[:, None, :]
        dist = np.linalg.norm(delta, axis=2)
        valid = (dist > 1e-8) & (dist <= 2.5)
        direction = -np.sum(delta / np.maximum(dist[:, :, None], 1e-8)*valid[:, :, None], axis=1)
    direction = direction / np.maximum(np.linalg.norm(direction, axis=1, keepdims=True), 1e-8)
    return (.15 + 2.35*d)[:, None] * direction


def allocate(d, fixed, budget, follower):
    # Deliberately global normalization for a matched-force diagnostic.
    weights = follower + (1-follower)*np.maximum(d[~fixed], 0)**4
    if float(weights.sum()) < 1e-15:
        weights = np.ones_like(weights)
    active = np.zeros((len(d), 3))
    active[~fixed, 0] = budget * weights / weights.sum()
    return active


def force(x, repulsion, cutoff, bonds=None, rest=None):
    delta = x[None, :, :] - x[:, None, :]
    dist = np.linalg.norm(delta, axis=2)
    valid = dist > 1e-8
    overlap = np.maximum(1-dist, 0)
    if bonds is None:
        magnitude = np.where(valid & (dist <= cutoff), .49 - repulsion*overlap, 0.)
    else:
        magnitude = np.where(valid, -repulsion*overlap, 0.) + 4*(dist-rest)*bonds
    return np.sum(delta / np.maximum(dist[:, :, None], 1e-8)*magnitude[:, :, None], axis=1)


def passive_force(x):
    # E015 uses .7**2 (not the rounded .49 used by E017/E018).
    delta = x[None, :, :] - x[:, None, :]
    dist = np.linalg.norm(delta, axis=2)
    valid = (dist > 1e-8) & (dist <= 2.5)
    magnitude = np.where(valid, .7**2 - 4*np.maximum(1-dist, 0), 0.)
    return np.sum(delta / np.maximum(dist[:, :, None], 1e-8)*magnitude[:, :, None], axis=1)
