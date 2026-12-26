# Reusing routes and flows after a capacity change

Open [capacity_updates.ipynb](capacity_updates.ipynb) for the timing comparison, or view the [PNG](figures/main_time.png) or [vector PDF](figures/main_time.pdf). **Run All** redraws the chart offline from [576 timed assignments](data/timings.csv). It needs only a Python kernel with NumPy, pandas and Matplotlib. The last cell opts into a separate run.

## Reproduce the figure

Run these commands from this directory using the project's Python environment. The original plot used NumPy 2.4.4, pandas 3.0.2 and Matplotlib 3.10.9.

```sh
PY=../../.venv/bin/python
"$PY" plots.py
```

Each line joins the median cold and warm times for one capacity update over three paired repetitions. The notebook computes speedups from cold time divided by warm time within each pair, then takes medians across repeats and across draws. Reuse was faster for 94 of 96 draws. Eight warm starts passed the first full gap check. They include the cost of verification.

## Optional native runs

Use Linux, a C++20 compiler, GNU Make and Eigen headers. The runner uses the project's [pinned benchmark inputs](../../scripts/benchmark_data.py) in `build/benchmark-data` at the repository root. If the two TNTP datasets are missing, this one-time command fetches them and checks their hashes. Skip it with a populated cache.

```sh
PYTHONPATH=../../scripts "$PY" -c 'from pathlib import Path; from benchmark_data import prepare_data; prepare_data(Path("../../build/benchmark-data"), ["SiouxFalls","ChicagoSketch"], None)'
```

```sh
make test
# Replay three recorded cases, one per pattern. Case indices start at zero.
"$PY" run.py --dataset SiouxFalls --cases 0 20 40 --output build/replay
# Generate one fresh draw per pattern and time one pair per draw.
"$PY" run.py --dataset SiouxFalls --draws 1 --seed 742 --repeats 1 --output build/fresh
"$PY" plots.py build/fresh/timings.csv --output build/fresh/figures
```

Choose a new output directory for each run. Omitting both `--cases` and `--draws` replays the entire recorded plan for the chosen dataset, with three repeats by default. The other dataset is `ChicagoSketch`. The runner builds the native library locally, writes the capacity plan, run settings, source solves and target measurements, and stops on a failed check.

## What was measured

- Every draw has a separately solved [source equilibrium](data/bases.csv). Each arm inherits the same full native state via Linux copy-on-write. Cold clears that state and builds a feasible assignment. Warm keeps routes and flows and tests them under the new capacities before adding routes. The order alternates by case and repeat.
- [The driver](replay.cpp) uses the project's single-threaded route-based Newton solver with one origin pass and three full passes. It checks the full relative gap initially and after each sweep, up to 600 sweeps. Production normally checks every ten sweeps. Both the native and [independently recomputed](verify.hpp) absolute gaps must be at most 10⁻¹². The verifier also checks routes, demand, node balance, link flows, costs, total travel time and the objective. A small gap can still leave the sign of a minute travel-time change uncertain.
- Time covers applying the vector, any reset, initialization, solving and stopping checks. Source solves, snapshot creation and post-solve validation are excluded. The compact runner uses one continuous timer and runs cases sequentially. Original timings summed the capacity copy and solve intervals. Chicago Sketch used up to six concurrent cases on separate CPUs, with each pair on one CPU. Expect machine-dependent timings.
- Both networks use unrestricted transit and original demand, including fractional trips in Chicago Sketch. The [recorded inputs and environment](data/provenance.json) identify the capacity plans, demand and link order by hash.

## Sampling

[The sampler](sample.py) draws with replacement from [348 anonymous capacity transitions](data/calibration.npz) observed between consecutive assignments in Sioux Falls network-design experiments. Both endpoints were feasible. The observations include trial evaluations and are correlated. Changes of at most 0.001% of source capacity were suppressed. The pools contain 56 single increases, 172 mixed pairs and 117 mixed updates of three or more links. Three one-direction broad updates fall outside these patterns.

Each template stores both endpoints as fractions of the available range from 90% to 110% of nominal capacity. Links are reassigned without replacement within volume-to-capacity quartiles at the lower bounds. A common random factor from 0.97 to 1 scales both investments above the floor, reduced if necessary to fit both budgets. Placements must preserve signed edit counts. The budget is 100,000 at five units per capacity unit on Sioux Falls and 50,000 at one per unit on Chicago Sketch.

Seed 37144 reproduces the [Sioux Falls](data/SiouxFalls.npz) and [Chicago Sketch](data/ChicagoSketch.npz) vectors exactly with the recorded NumPy version. The design balances patterns with 20 and 12 draws per pattern respectively. Transferring counts from 76 to 2,176 eligible links reduces the share affected. These samples test reuse under specific changes. Their frequencies do not estimate typical changes in other networks.
