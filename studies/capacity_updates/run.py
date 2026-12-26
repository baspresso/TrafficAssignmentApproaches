"""Replay saved or seeded capacity updates with the project's native Newton solver."""
import argparse
import csv
import ctypes as ct
import json
import math
import os
from pathlib import Path
import subprocess
import sys

# Fork only a single-threaded process. The notebook launches this script separately.
for var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[var] = "1"
import numpy as np
from sample import DATA, NETWORKS, generate, validate_plan

HERE = DATA.parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
import benchmark_data as bd

FIELDS = ("dataset case_index case regime draw repeat position start cpu seconds sweeps gap "
          "independent_gap od_error flow_error balance cost_error min_flow tstt independent_tstt "
          "objective independent_objective routes target status valid").split()


def load_network(name, meta):
    cache = ROOT / "build" / "benchmark-data"
    for tag, (_, checksum) in bd.SOURCES[name].items():
        path = cache / f"{name}_{tag}.tntp"
        if not path.exists():
            raise FileNotFoundError(f"Missing {path.name}. See README.md for benchmark input setup.")
        if bd.sha256(path.read_bytes()) != checksum:
            raise ValueError(f"Input checksum mismatch for {path.name}")
    data = bd.load_input(cache, name)
    if bd.array_sha256(data.links) != meta["links"] or bd.array_sha256(data.demand) != meta["demand"]:
        raise ValueError("Link order or demand differs from the study")
    return data


def native_library():
    subprocess.run(["make", "-s", "all"], cwd=HERE, check=True)
    lib = ct.CDLL(str(HERE / "build" / "replay.so"))
    array = np.ctypeslib.ndpointer(np.float64, flags="C_CONTIGUOUS")
    lib.create.argtypes = [ct.c_int, ct.c_int, ct.c_int, array, array]
    lib.create.restype = ct.c_void_p
    lib.replay.argtypes = [ct.c_void_p, ct.c_int, ct.c_int, array, array]
    lib.replay.restype = ct.c_char_p
    lib.destroy.argtypes = [ct.c_void_p]
    lib.destroy.restype = None
    return lib


def snapshot_call(lib, handle, start, source, target):
    """Each child inherits the same solved routes, flows and solver state."""
    read, write = os.pipe()
    pid = os.fork()
    if pid == 0:
        os.close(read)
        try:
            with os.fdopen(write, "wb") as pipe:
                pipe.write(lib.replay(handle, start == "cold", len(source), source, target))
        except BaseException:
            os._exit(1)
        os._exit(0)
    os.close(write)
    with os.fdopen(read, "rb") as pipe:
        result = pipe.read()
    if os.waitpid(pid, 0)[1] != 0:
        raise RuntimeError(f"{start} snapshot worker failed")
    return result


def validated(raw):
    if raw.startswith(b"ERROR"):
        raise RuntimeError(raw.decode())
    row = json.loads(raw)
    finite = all(math.isfinite(v) for k, v in row.items() if k != "status")
    if not finite or max(abs(row[k]) for k in ("gap", "independent_gap")) > 1e-12:
        row["status"] = "gap_failed"
    elif (max(abs(row[k]) for k in ("od_error", "flow_error", "balance", "cost_error")) >= 1e-7
          or row["min_flow"] < -1e-8):
        row["status"] = "infeasible"
    return dict(row, target=1e-12, valid=row["status"] == "ok")


def run_case(lib, data, plan, i, repeats, cpu, bases, timings):
    name = str(plan["case"][i])
    tags = dict(dataset=data.name, case_index=i, case=name, regime=plan["regime"][i],
                draw=int(name.split("-")[1]), cpu=cpu)
    source, target = plan["source"][i], plan["target"][i]
    links = data.links.copy(order="C")
    links[:, 2] = source
    handle = lib.create(data.n_nodes, len(data.demand), len(links), links, data.demand)
    if not handle:
        raise RuntimeError("Network construction failed")
    try:
        base = validated(lib.replay(handle, True, len(source), source, source))
        bases.writerow(dict(tags, start="cold", repeat=0, position=0, **base))
        if not base["valid"]:
            raise RuntimeError(f"Invalid source equilibrium for {name}")
        for repeat in range(1, repeats + 1):
            order = ("warm", "cold") if (i + repeat) % 2 else ("cold", "warm")
            for position, start in enumerate(order, 1):
                result = validated(snapshot_call(lib, handle, start, source, target))
                timings.writerow(dict(tags, start=start, repeat=repeat, position=position, **result))
                if not result["valid"]:
                    raise RuntimeError(f"Invalid {start} solve for {name}, repeat {repeat}")
    finally:
        lib.destroy(handle)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--dataset", required=True, choices=NETWORKS)
    p.add_argument("--draws", type=int, help="Generate this many draws per pattern instead of replaying")
    p.add_argument("--seed", type=int, help="Random seed for --draws (default 37144)")
    p.add_argument("--cases", type=int, nargs="+", help="Zero-based rows of the selected plan")
    p.add_argument("--repeats", type=int, default=3)
    p.add_argument("--output", type=Path, required=True, help="New output directory")
    args = p.parse_args()
    meta = json.loads((DATA / "provenance.json").read_text())["datasets"][args.dataset]
    if args.draws is None:
        if args.seed is not None:
            p.error("--seed requires --draws")
        path = DATA / f"{args.dataset}.npz"
        if bd.sha256(path.read_bytes()) != meta["plan_sha256"]:
            raise ValueError("Recorded plan checksum mismatch")
        with np.load(path, allow_pickle=False) as archive:
            plan = dict(archive)
        validate_plan(args.dataset, plan)
    else:
        if args.seed is None:
            args.seed = 37144
        plan = generate(args.dataset, args.draws, args.seed)
    indices = range(len(plan["case"]))
    cases = args.cases or list(indices)
    if args.repeats < 1 or len(set(cases)) != len(cases) or any(i not in indices for i in cases):
        p.error("Expected positive repeats and unique, valid case indices")
    if args.output.exists():
        p.error("Choose a new --output directory")
    data = load_network(args.dataset, meta)
    lib = native_library()
    if len(os.listdir("/proc/self/task")) != 1:
        raise RuntimeError("A single-threaded process is required for native snapshots")
    cpu = min(os.sched_getaffinity(0))
    os.sched_setaffinity(0, {cpu})
    out = args.output
    out.mkdir(parents=True, exist_ok=False)
    np.savez_compressed(out / "plan.npz", **plan)
    info = dict(dataset=args.dataset, draws=args.draws, seed=args.seed, cases=cases,
                repeats=args.repeats, cpu=cpu, target=1e-12, numpy=np.__version__,
                plan_sha256=bd.sha256((out / "plan.npz").read_bytes()),
                library_sha256=bd.sha256((HERE / "build/replay.so").read_bytes()))
    (out / "run.json").write_text(json.dumps(info, indent=2) + "\n")
    with (out / "bases.csv").open("w", newline="") as b, (out / "timings.csv").open("w", newline="") as t:
        bases, timings = (csv.DictWriter(f, FIELDS, lineterminator="\n") for f in (b, t))
        bases.writeheader()
        timings.writeheader()
        for i in cases:
            run_case(lib, data, plan, i, args.repeats, cpu, bases, timings)
            b.flush()
            t.flush()
    print(f"{args.dataset} · {len(cases)} cases · {args.repeats} pairs per case")


if __name__ == "__main__":
    main()
