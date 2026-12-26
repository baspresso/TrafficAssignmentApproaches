"""Sample paired capacity vectors from anonymous Sioux Falls transitions."""
from collections.abc import Mapping
from pathlib import Path

import numpy as np


DATA = Path(__file__).resolve().parent / "data"
NETWORKS = {"SiouxFalls": (100_000, 5), "ChicagoSketch": (50_000, 1)}
PATTERNS = ("Single", "Pair", "Broad")
CUTOFF = 1e-5  # 0.001% of the source capacity


def _grid(dataset, data):
    if not isinstance(dataset, str) or dataset not in NETWORKS:
        raise ValueError("Expected SiouxFalls or ChicagoSketch")
    prefix = "sf" if dataset == "SiouxFalls" else "cs"
    return data[prefix + "_lo"], data[prefix + "_hi"], data[prefix + "_rank"]


def _patterns(up, down):
    return ((up == 1) & (down == 0),
            (up == 1) & (down == 1),
            (up > 0) & (down > 0) & (up + down > 2))


def validate_plan(dataset, plan):
    """Check both endpoints and the signed edits in native directed link order."""
    with np.load(DATA / "calibration.npz", allow_pickle=False) as data:
        lo, hi, ranks = _grid(dataset, data)
    budget, multiplier = NETWORKS[dataset]
    if not isinstance(plan, Mapping) or set(plan) != {"source", "target", "case", "regime"}:
        raise ValueError("Expected source, target, case and regime arrays")
    source, target, cases, regimes = (np.asarray(plan[k]) for k in ("source", "target", "case", "regime"))
    if source.ndim != 2 or not len(source) or source.shape[1] != len(lo) or target.shape != source.shape:
        raise ValueError("Expected matching nonempty case-by-link matrices")
    for x in (source, target):
        if x.dtype != np.float64 or not np.isfinite(x).all():
            raise ValueError("Capacities must be finite float64 values")
        if (x < lo - 1e-7).any() or (x > hi + 1e-7).any():
            raise ValueError("Capacity outside link bounds")
        if ((x - lo).sum(axis=1) * multiplier > budget + 1e-5).any():
            raise ValueError("Investment exceeds budget")
    for labels in (cases, regimes):
        if labels.shape != (len(source),) or labels.dtype.kind != "U" or not np.char.strip(labels).all():
            raise ValueError("Expected one nonempty string per row")
    if len(np.unique(cases)) != len(source) or len(np.unique(np.c_[source, target], axis=0)) != len(source):
        raise ValueError("Duplicate case name or capacity pair")
    change = (target - source) / source
    eligible = np.zeros(len(lo), dtype=bool)
    eligible[ranks] = True
    if change[:, ~eligible].any() or ((change != 0) & (abs(change) <= CUTOFF)).any():
        raise ValueError("An edit affects an ineligible link or falls below the change threshold")
    patterns = _patterns((change > 0).sum(axis=1), (change < 0).sum(axis=1))
    if not np.logical_or.reduce([(regimes == name) & mask for name, mask in zip(PATTERNS, patterns)]).all():
        raise ValueError("Edit counts or signs disagree with the regime")


def generate(dataset, draws, seed=37144):
    """Return draws per pattern, with separate random streams per network and pattern."""
    if (any(isinstance(n, bool) or not isinstance(n, (int, np.integer)) for n in (draws, seed))
            or draws < 1 or seed < 0):
        raise ValueError("Expected a positive integer draws and a nonnegative integer seed")
    with np.load(DATA / "calibration.npz", allow_pickle=False) as data:
        lo, hi, ranks = _grid(dataset, data)
        original, uv, up, down = (data[k] for k in ("sf_rank", "uv", "up", "down"))
    budget, multiplier = NETWORKS[dataset]
    width = hi - lo
    same_network = dataset == "SiouxFalls"
    items = []
    for j, mask in enumerate(_patterns(up, down)):
        rng = np.random.default_rng((int(seed), int(not same_network), j))
        support = np.flatnonzero(mask)
        for draw in range(1, int(draws) + 1):
            i = rng.choice(support)
            changed = np.flatnonzero(uv[i, 0] != uv[i, 1])
            for _ in range(500):
                # Transfer the entire pair together, preserving the V/C quartile of each link.
                dest = np.empty(uv.shape[2], dtype=int)
                for links, pool in zip(original, ranks):
                    dest[links] = rng.choice(pool, len(links), replace=False)
                if same_network and np.array_equal(np.sort(dest[changed]), changed):
                    continue
                investment = np.zeros((2, len(lo)))
                investment[:, dest] = uv[i] * width[dest]
                cap = budget * (1 - 1e-10) / (multiplier * investment.sum(axis=1).max())
                source, target = lo + min(rng.uniform(.97, 1), cap) * investment
                change = (target - source) / source
                if (change > CUTOFF).sum() == up[i] and (change < -CUTOFF).sum() == down[i]:
                    items.append((source, target, f"{PATTERNS[j]}-{draw:02d}", PATTERNS[j]))
                    break
            else:
                raise ValueError(f"Could not place template {i} within the budget and edit threshold")
    plan = dict(zip(("source", "target", "case", "regime"), map(np.stack, zip(*items))))
    validate_plan(dataset, plan)
    return plan
