# SpOC4 — Keplerian Tomato Traveling Salesperson

This repository contains a time-aware heuristic solver for the easy/small instance of ESA's SpOC4 challenge. It models each tomato as an orbit around the Moon and uses the supplied Lambert transfer calculation to check every selected maneuver.

## Current validated result

- Mission completion time: **166.114706 days**
- Tomatoes visited: **49 / 49**, each exactly once
- High-ΔV exceptions: **5 / 5**
- Official fitness constraints: **all satisfied**

This is a feasible validated solution. The heuristic does not prove that this is the global minimum.

## Problem model

A solution chromosome is

```text
x = [departure times (N-1), flight times (N-1), tomato order (N)]
```

For 49 tomatoes, that is 145 values and 48 transfers. The objective is the arrival time at the last tomato. Every tomato must appear exactly once; each flight must obey the time order; and transfers must stay within the normal ΔV limit, except for at most five allowed high-ΔV maneuvers.

Transfer cost depends on both the departure time and time of flight. The graph is therefore directed and time-dependent: one fixed cost per pair of tomatoes is not enough to decide a route.

## How the solver works

1. **Load candidate matrices.** The three `.npy` matrices provide sampled transfer hints. They prioritize arcs; they are not treated as final proof of feasibility.
2. **Build and repair a directed feasibility graph.** Arcs are classified as normal, exception, or unknown. A SciPy mixed-integer linear program (MILP) searches for a low-penalty Hamilton path. A dummy node represents the two endpoints, and Miller–Tucker–Zemlin ordering constraints prevent disconnected subtours. Unknown arcs on a proposed path are sampled and checked with the Lambert solver.
3. **Decode and vary visit orders.** A multi-step permutation decoder joins feasible route fragments. Randomized swap, reverse, and relocate moves generate neighboring orders.
4. **Schedule each order in time.** A dynamic program tracks the earliest arrival for each number of exceptions used. The transfer oracle samples departure and flight-time candidates, refines promising feasible regions with Nelder–Mead, and checks candidates with the exact transfer function. Waiting is allowed at every tomato.
5. **Search for better routes.** Simulated-annealing acceptance sometimes keeps a slower neighbor temporarily, which helps escape local minima. A validated incumbent is checked at startup and retained unless a better route is found.
6. **Validate before saving.** The selected chromosome is rechecked with the challenge's Lambert transfer calculation and `KTTSP.fitness` before it is written.

The graph MILP is a route-order seed; it does not optimize mission time. The time-dependent scheduler and route search determine the final objective.

## Run it

From the repository folder, with Conda installed:

```powershell
conda env create -f environment.yml
conda activate kttsp
python validate_solution.py
python main.py --seconds 300 --output solution.json
```

The optimizer uses `solution.json` as its incumbent by default. Supply `--incumbent path/to/another.json` to start from a different validated candidate. Use `--seed 20261120` to make the randomized search repeatable. The `--seconds` budget applies to route search after graph preparation; graph preparation can add runtime.

To also write the competition submission file:

```powershell
python main.py --seconds 300 --output solution.json --submission submission.json --problem-id small
```

The validator prints the total mission time and the full route report: each tomato-to-tomato transfer, waiting time, departure, flight duration, arrival, ΔV, and any exception used.

## Project files

| File | Purpose |
|---|---|
| `main.py` | Command-line entry point for the optimizer. |
| `solver.py` | Graph construction, route search, time scheduling, validation, and reporting. |
| `src/kttsp_class.py` | Challenge instance loader, Lambert transfer cost, bounds, and official fitness function. |
| `data/spoc4/kttsp/problems/easy.kttsp` | The 49-tomato input instance and its limits. |
| `dv_matrix.npy`, `tof_matrix.npy`, `tstart_matrix.npy` | Sampled transfer hints used to guide the search. |
| `solution.json` | Validated solution chromosome and report data. |
| `submission.json` | Competition submission payload for the same chromosome. |
| `validate_solution.py` | Revalidates `solution.json` and prints its route. |
| `environment.yml` | Conda dependencies: Python 3.12, PyKEP 2.6, NumPy, and SciPy. |
| `DEFENSE_GUIDE_SQ.md` | Albanian explanation, complexity notes, and practice questions. |

## Algorithm and limits

The order-search problem contains a factorial number of possible permutations. The solver uses a MILP seed, heuristic graph repair, dynamic programming over the small exception budget, and randomized local search instead of enumerating all orders. The MILP is NP-hard in the worst case. Transfer sampling and Nelder–Mead are numerical heuristics, so the search can miss better transfer windows or routes.

Exact validation establishes that the saved chromosome satisfies the instance constraints. It does not establish global optimality. The included result is for the easy/small instance; medium and hard instances require additional performance work.