"""Time-aware solver for the ESA SpOC4 Keplerian Tomato TSP.

The sampled matrices are only used to prioritize promising directed arcs. A
returned schedule is built by searching transfer times after each actual
arrival and is checked with the repository's Lambert-based KTTSP class.
"""

from __future__ import annotations

import argparse
import json
import math
import random
import sys
import time
from dataclasses import dataclass
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp, minimize
from scipy.sparse import coo_matrix

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT / "src"))
from kttsp_class import KTTSP  # noqa: E402


@dataclass(frozen=True)
class Transfer:
    departure: float
    tof: float
    dv: float

    @property
    def arrival(self) -> float:
        return self.departure + self.tof


def load_candidate_matrices(n: int):
    """Load the existing sampled matrices and reject stale dimensions."""
    names = ("dv_matrix.npy", "tof_matrix.npy", "tstart_matrix.npy")
    arrays = [np.load(ROOT / name) for name in names]
    if any(a.shape != (n, n) for a in arrays):
        raise ValueError(
            f"Candidate matrices must all have shape {(n, n)}; got "
            f"{[a.shape for a in arrays]}. Rebuild them for this instance."
        )
    return arrays


def minimum_sampled_dv(problem: KTTSP, dv_matrix, tof_matrix, tstart_matrix,
                       i: int, j: int):
    """Search an unclassified pair over the full mission window.

    The existing matrices are seed points, not proofs of impossibility. A
    modest global grid is followed by local Nelder-Mead refinement from the
    best samples. Any accepted edge is subsequently rechecked by the official
    transfer function at the exact returned epoch and flight time.
    """
    min_tof = float(problem.min_tof)
    tmax = float(problem.max_time)
    starts = []
    hint = (float(tstart_matrix[i, j]), float(tof_matrix[i, j]))
    if all(math.isfinite(v) for v in hint) and hint[0] + hint[1] <= tmax:
        starts.append(hint)

    tofs = (min_tof, .05, .1, .2, .35, .5, .75, 1., 1.5, 2., 3.,
            4., 6., 8., 12., 20., 30., 45., 60., 90., 120., 180.)
    departures = np.linspace(0.0, max(0.0, tmax-min_tof), 41)
    sampled = []
    best = (math.inf, 0.0, min_tof)
    for dep in departures:
        for tof in tofs:
            if tof < min_tof or dep + tof > tmax:
                continue
            dv = float(problem.compute_transfer(i, j, float(dep), float(tof)))
            if dv < best[0]:
                best = (dv, float(dep), float(tof))
            sampled.append((dv, float(dep), float(tof)))
    starts.extend((dep, tof) for _, dep, tof in sorted(sampled)[:6])
    for _ in range(4):
        dep = random.uniform(0.0, max(0.0, tmax-min_tof))
        tof = min(random.choice(tofs[1:]), tmax-dep)
        starts.append((dep, max(min_tof, tof)))

    def objective(z):
        dep, tof = float(z[0]), float(z[1])
        if dep < 0 or tof < min_tof or dep + tof > tmax:
            return 1e5 + max(0.0, dep+tof-tmax)*1e3
        dv = float(problem.compute_transfer(i, j, dep, tof))
        return dv if math.isfinite(dv) else 1e4

    for start in starts:
        result = minimize(objective, np.asarray(start), method="Nelder-Mead",
                          bounds=[(0.0, tmax-min_tof), (min_tof, tmax)],
                          options={"maxiter": 90, "xatol": 1e-3, "fatol": 1e-4})
        dep, tof = map(float, result.x)
        if 0 <= dep and min_tof <= tof and dep+tof <= tmax:
            dv = float(problem.compute_transfer(i, j, dep, tof))
            if dv < best[0]:
                best = (dv, dep, tof)
    return best


def static_hamilton_path(graph, exception_limit: int, forbidden, seconds=10.0):
    """Use a MILP and a dummy endpoint node to find a low-penalty Hamilton path."""
    n = graph.shape[0]
    dummy = n
    arcs = [(i, j) for i in range(n) for j in range(n)
            if i != j and (i, j) not in forbidden]
    arcs.extend((dummy, i) for i in range(n))
    arcs.extend((i, dummy) for i in range(n))
    m = len(arcs)
    costs = np.zeros(m + n, dtype=float)
    for k, (i, j) in enumerate(arcs):
        if i < n and j < n:
            category = int(graph[i, j])
            costs[k] = (0.0 if category == 2 else
                        1.0 if category == 1 else 1000.0)
            costs[k] += random.random() * 1e-5

    rows, lows, highs = [], [], []
    for node in range(n + 1):
        rows.append({k: 1.0 for k, (i, _) in enumerate(arcs) if i == node})
        lows.append(1.0); highs.append(1.0)
        rows.append({k: 1.0 for k, (_, j) in enumerate(arcs) if j == node})
        lows.append(1.0); highs.append(1.0)
    rows.append({k: 1.0 for k, (i, j) in enumerate(arcs)
                 if i < n and j < n and graph[i, j] == 1})
    lows.append(-np.inf); highs.append(float(exception_limit))
    # Miller–Tucker–Zemlin ordering constraints prevent disconnected subtours.
    for k, (i, j) in enumerate(arcs):
        if i < n and j < n:
            rows.append({m+i: 1.0, m+j: -1.0, k: float(n)})
            lows.append(-np.inf); highs.append(float(n-1))
    rr, cc, vv = [], [], []
    for r, row in enumerate(rows):
        for c, value in row.items():
            rr.append(r); cc.append(c); vv.append(value)
    matrix = coo_matrix((vv, (rr, cc)), shape=(len(rows), m+n)).tocsr()
    result = milp(
        c=costs,
        integrality=np.concatenate([np.ones(m, dtype=np.int8), np.zeros(n, dtype=np.int8)]),
        bounds=Bounds(np.concatenate([np.zeros(m), np.ones(n)]),
                      np.concatenate([np.ones(m), np.full(n, float(n))])),
        constraints=LinearConstraint(matrix, np.asarray(lows), np.asarray(highs)),
        options={"time_limit": seconds, "mip_rel_gap": 0.0},
    )
    if result.x is None:
        return None
    selected = [arcs[k] for k, v in enumerate(result.x[:m]) if v > .5]
    successor = dict(selected)
    route, node = [], successor.get(dummy)
    while node is not None and node != dummy and len(route) <= n:
        route.append(node); node = successor.get(node)
    return route if len(route) == n and node == dummy else None


def refine_feasibility_graph(problem: KTTSP, dv_matrix, tof_matrix, tstart_matrix,
                             max_refinements=100):
    """Repair missing sampled arcs until the static graph admits a valid path."""
    # Arc labels: 2 = normal, 1 = exception, 0 = unknown/unverified.
    graph = np.zeros_like(dv_matrix, dtype=np.int8)
    graph[np.isfinite(dv_matrix) & (dv_matrix <= problem.dv_threshold)] = 2
    graph[np.isfinite(dv_matrix) & (dv_matrix > problem.dv_threshold)
          & (dv_matrix <= problem.dv_threshold_exception)] = 1
    np.fill_diagonal(graph, 0)
    forbidden = set()
    for iteration in range(max_refinements):
        route = static_hamilton_path(graph, problem.n_dv_exception, forbidden)
        if route is None:
            return graph, None
        unknown = [(i, j) for i, j in zip(route, route[1:]) if graph[i, j] == 0]
        if not unknown:
            return graph, route
        # Verify every tentative arc by searching its actual transfer physics.
        added = False
        for i, j in unknown:
            dv, dep, tof = minimum_sampled_dv(problem, dv_matrix, tof_matrix,
                                               tstart_matrix, i, j)
            exact = float(problem.compute_transfer(i, j, dep, tof))
            if exact <= problem.dv_threshold + 1e-8:
                graph[i, j] = 2; added = True
                dv_matrix[i, j], tstart_matrix[i, j], tof_matrix[i, j] = exact, dep, tof
                print(f"  graph repair {iteration+1}: {i}->{j} normal ({exact:.3f} m/s)", flush=True)
            elif exact <= problem.dv_threshold_exception + 1e-8:
                graph[i, j] = 1; added = True
                dv_matrix[i, j], tstart_matrix[i, j], tof_matrix[i, j] = exact, dep, tof
                print(f"  graph repair {iteration+1}: {i}->{j} exception ({exact:.3f} m/s)", flush=True)
            else:
                forbidden.add((i, j))
                print(f"  graph repair {iteration+1}: reject {i}->{j} ({exact:.3f} m/s)", flush=True)
        if not added and len(forbidden) > 1000:
            return graph, None
    return graph, None


class TransferOracle:
    """Find an early sampled transfer after a given arrival time.

    Waiting is represented by later departure samples. Every transfer returned
    is checked with KTTSP.compute_transfer at its exact departure and tof. The
    grid is an optimization approximation; the final validator is authoritative.
    """

    def __init__(self, problem: KTTSP, dv_matrix, tof_matrix, tstart_matrix,
                 departure_step: float = 0.25):
        self.problem = problem
        self.dv_matrix = dv_matrix
        self.tof_matrix = tof_matrix
        self.tstart_matrix = tstart_matrix
        self.departure_step = departure_step
        self.t0 = float(problem.t0.mjd2000)
        self.tmax = float(problem.max_time)
        self.min_tof = float(problem.min_tof)
        self.cache: dict[tuple[int, int, float, float], Transfer | None] = {}

        values = {self.min_tof}
        # Coarse, logarithmic flight-time grid keeps candidate decoding fast.
        # Exact validation is done by the challenge implementation afterward.
        for x in (0.025, 0.05, 0.1, 0.2, 0.35, 0.5, 0.75, 1.0, 1.5,
                  2.0, 3.0, 4.0, 5.0, 7.0, 10.0, 12.0, 15.0, 20.0,
                  30.0, 45.0, 60.0, 90.0, 120.0, 180.0):
            if self.min_tof <= x <= self.tmax:
                values.add(float(x))
        self.tofs = sorted(x for x in values if self.min_tof <= x <= self.tmax)

    def earliest(self, i: int, j: int, ready: float, limit: float) -> Transfer | None:
        # Preserve exact readiness so a cached transfer cannot depart early.
        key = (i, j, float(ready), float(limit))
        if key in self.cache:
            return self.cache[key]

        ready = max(self.t0, float(ready))
        best: Transfer | None = None

        # Existing matrices provide a hint only; verify it at the actual epoch.
        hint_dv = float(self.dv_matrix[i, j])
        hint_dep = float(self.tstart_matrix[i, j])
        hint_tof = float(self.tof_matrix[i, j])
        if (math.isfinite(hint_dv) and hint_dv <= limit + 1e-9
                and math.isfinite(hint_dep) and math.isfinite(hint_tof)
                and hint_dep + 1e-9 >= ready
                and hint_dep + hint_tof <= self.tmax + 1e-9):
            actual = float(self.problem.compute_transfer(i, j, hint_dep, hint_tof))
            if actual <= limit + 1e-9:
                best = Transfer(hint_dep, hint_tof, actual)

        departures = [ready + offset for offset in
                      (0.0, .25, .5, .75, 1.0, 1.5, 2.0, 3.0, 4.0,
                       6.0, 8.0, 12.0, 16.0)]
        for departure in departures:
            if departure > self.tmax:
                continue
            found_at_departure = None
            for tof in self.tofs:
                arrival = departure + tof
                if arrival > self.tmax + 1e-9:
                    break
                if best is not None and arrival >= best.arrival - 1e-9:
                    break
                dv = float(self.problem.compute_transfer(i, j, departure, tof))
                if dv <= limit + 1e-9:
                    found_at_departure = Transfer(departure, tof, dv)
                    break  # sorted flight times: earliest arrival at this departure
            if found_at_departure is not None:
                # The first feasible departure is the earliest possible
                # departure. Prefer the first feasible flight-time sample;
                # the route search later improves this choice through
                # neighboring permutations and denser grids.
                best = found_at_departure

        # Polish a feasible coarse sample for an earlier arrival, or search
        # for a feasible window when the coarse grid found none. This follows
        # the published SpOC4 transfer objective, where feasibility takes
        # priority and the arrival epoch is minimized inside feasible basins.
        dep_hi = self.tmax - self.min_tof
        tof_hi = self.tmax - ready
        if ready <= dep_hi and tof_hi >= self.min_tof:
            starts = []
            if best is not None:
                starts.extend((best.departure + shift, best.tof)
                              for shift in (0.0, -0.25, -0.5, -1.0, -2.0)
                              if ready <= best.departure + shift <= dep_hi)
                starts.extend((ready + offset, best.tof)
                              for offset in (0.0, .5, 1.0, 2.0, 4.0)
                              if ready + offset <= dep_hi)
            if (math.isfinite(hint_dep) and math.isfinite(hint_tof)
                    and hint_dep >= ready and hint_dep + hint_tof <= self.tmax):
                starts.append((hint_dep, hint_tof))
            for offset, tof0 in ((0, .2), (0, 1), (0, 4), (2, .5),
                                 (5, 2), (10, 8), (20, 1), (30, 5)):
                dep0 = min(dep_hi, ready + offset)
                starts.append((dep0, min(max(self.min_tof, tof0), self.tmax-dep0)))
            for _ in range(2 if best is not None else 4):
                dep0 = random.uniform(ready, dep_hi)
                tof0 = min(random.choice((.2, .5, 1, 2, 4, 8, 15, 30)),
                           self.tmax - dep0)
                starts.append((dep0, max(self.min_tof, tof0)))

            def objective(z):
                dep, tof = float(z[0]), float(z[1])
                arrival = dep + tof
                if dep < ready - 1e-8 or tof < self.min_tof or arrival > self.tmax:
                    return 1e5 + max(0.0, arrival-self.tmax) * 1e3
                dv = float(self.problem.compute_transfer(i, j, dep, tof))
                if not math.isfinite(dv):
                    return 1e4
                if dv <= limit + 1e-9:
                    return -1.0 / max(arrival, 1e-3)
                return dv - limit + 1e-5 * arrival

            bounds = [(ready, dep_hi), (self.min_tof, tof_hi)]
            for start in starts:
                result = minimize(
                    objective, np.asarray(start), method="Nelder-Mead",
                    bounds=bounds,
                    options={"maxiter": 70, "xatol": 2e-4, "fatol": 1e-5},
                )
                dep, tof = map(float, result.x)
                if dep + tof > self.tmax + 1e-8 or dep < ready - 1e-8:
                    continue
                actual = float(self.problem.compute_transfer(i, j, dep, tof))
                if actual <= limit + 1e-9:
                    candidate = Transfer(dep, tof, actual)
                    if best is None or candidate.arrival < best.arrival:
                        best = candidate

        self.cache[key] = best
        return best


class RouteGenerator:
    """Multi-step permutation decoder following the published SpOC4 method."""

    def __init__(self, dv_matrix, tof_matrix, tstart_matrix,
                 dv_limit: float, dv_exception: float, exception_budget: int):
        self.n = dv_matrix.shape[0]
        self.exception_budget = exception_budget
        self.graph = np.zeros((self.n, self.n), dtype=np.int8)
        self.graph[np.isfinite(dv_matrix) & (dv_matrix <= dv_limit)] = 2
        self.graph[np.isfinite(dv_matrix) & (dv_matrix > dv_limit)
                   & (dv_matrix <= dv_exception)] = 1
        np.fill_diagonal(self.graph, 0)
        self.permutation = None
        self.permutation_penalty = math.inf
        self.stagnation = 0
        self.best_progress = -1
        self.best_progress_time = math.inf
        self.progress_route = None

    def _merge(self, fragments, threshold, allow_insert):
        changed = True
        while changed:
            changed = False
            for a in range(len(fragments)):
                if changed:
                    break
                for b in range(len(fragments)):
                    if a == b:
                        continue
                    left, right = fragments[a], fragments[b]
                    if self.graph[left[-1], right[0]] >= threshold:
                        fragments[a] = left + right
                        del fragments[b]
                        changed = True
                        break
                    if allow_insert:
                        for pos in range(len(left) - 1):
                            if (self.graph[left[pos], right[0]] >= threshold
                                    and self.graph[right[-1], left[pos + 1]] >= threshold):
                                fragments[a] = left[:pos + 1] + right + left[pos + 1:]
                                del fragments[b]
                                changed = True
                                break
                        if changed:
                            break
        return fragments

    def decode(self, permutation):
        """Join normal-arc fragments first, then use exception arcs if needed."""
        fragments = [[int(permutation[0])]]
        for node in permutation[1:]:
            node = int(node)
            if self.graph[fragments[-1][-1], node] == 2:
                fragments[-1].append(node)
            else:
                fragments.append([node])
        fragments = self._merge(fragments, 2, True)
        fragments = self._merge(fragments, 1, True)
        route = [node for fragment in fragments for node in fragment]
        return route

    def static_violations(self, route):
        cats = [int(self.graph[a, b]) for a, b in zip(route, route[1:])]
        return sum(c == 0 for c in cats), sum(c == 1 for c in cats)

    def one(self, deadline: float):
        if time.monotonic() >= deadline:
            return None
        if self.permutation is None or self.stagnation >= 1200:
            self.permutation = list(range(self.n))
            random.shuffle(self.permutation)
            self.permutation_penalty = math.inf
            self.stagnation = 0
        candidate = (self.progress_route.copy()
                     if self.progress_route is not None and random.random() < 0.8
                     else self.permutation.copy())
        # Randomized local search with exponentially distributed swap count.
        swaps = 1
        while swaps < 8 and random.random() < 0.5:
            swaps += 1
        # Preserve the validated prefix and explore the suffix around the
        # first transfer that the current order could not schedule.
        tail_start = max(0, min(self.n - 2, self.best_progress - 6))
        first = tail_start if random.random() < 0.6 else random.randrange(tail_start + 1)
        for _ in range(swaps):
            a, b = random.sample(range(first, self.n), 2)
            candidate[a], candidate[b] = candidate[b], candidate[a]
        route = self.decode(candidate)
        impossible, exceptions = self.static_violations(route)
        penalty = (self.n + 1) ** 2 * impossible + (self.n + 1) * max(
            0, exceptions - self.exception_budget
        )
        if penalty < self.permutation_penalty or random.random() < 0.08:
            self.permutation = candidate
            self.permutation_penalty = penalty
            self.stagnation = 0 if penalty == 0 else self.stagnation + 1
        else:
            self.stagnation += 1
        # Evaluate this neighbor even when its static score ties the incumbent;
        # its actual scheduled prefix is the signal for the physical search.
        return route

    def report_progress(self, route, progress, failure=None):
        failure_time = failure[2] if failure is not None else math.inf
        if (progress > self.best_progress
                or (progress == self.best_progress and failure_time < self.best_progress_time)):
            self.best_progress = progress
            self.best_progress_time = failure_time
            self.progress_route = list(route)
            detail = ""
            if failure is not None:
                i, j, arrival = failure
                detail = f"; stuck at {i}->{j} near day {arrival:.3f}"
            print(f"  best scheduled prefix: {progress}/{self.n-1} transfers{detail}", flush=True)


def schedule_route(problem: KTTSP, route: list[int], oracle: TransferOracle,
                   sampled_dv, exception_budget: int):
    """Schedule a route by DP, keeping earliest arrival per exception count.

    Earlier arrival dominates later arrival because waiting is allowed at every stop.
    """
    # used -> (arrival, departures, tofs)
    states = {0: (float(problem.t0.mjd2000), [], [])}
    for i, j in zip(route, route[1:]):
        next_states = {}
        known_dv = float(sampled_dv[i, j])
        for used, (ready, deps, tofs) in states.items():
            limits = [float(problem.dv_threshold)]
            if known_dv > problem.dv_threshold + 1e-9 and used < exception_budget:
                limits.insert(0, float(problem.dv_threshold_exception))
            candidates = []
            for limit in limits:
                tr = oracle.earliest(i, j, ready, limit)
                if tr is not None and all(
                    abs(tr.departure - old.departure) > 1e-9
                    or abs(tr.tof - old.tof) > 1e-9 for old in candidates
                ):
                    candidates.append(tr)
            for tr in candidates:
                new_used = used + int(tr.dv > problem.dv_threshold + 1e-9)
                if new_used > exception_budget:
                    continue
                old = next_states.get(new_used)
                if old is None or tr.arrival < old[0]:
                    next_states[new_used] = (tr.arrival, deps + [tr.departure],
                                             tofs + [tr.tof])
        if not next_states:
            arrival = min((state[0] for state in states.values()), default=float("inf"))
            return None, len(deps), (i, j, arrival)
        states = next_states
    used, (arrival, deps, tofs) = min(states.items(), key=lambda item: item[1][0])
    return (deps + tofs + route, arrival, used), len(route) - 1, None


def validate_chromosome(problem: KTTSP, x):
    n = problem.n_tomatoes
    errors = []
    if len(x) != 3 * n - 2:
        return False, None, [f"chromosome length {len(x)} != {3*n-2}"], [], 0
    m = n - 1
    times = [float(v) for v in x[:m]]
    tofs = [float(v) for v in x[m:2*m]]
    raw_order = x[2*m:]
    order = [int(v) for v in raw_order]
    if any(abs(float(v) - i) > 1e-9 for v, i in zip(raw_order, order)):
        errors.append("route indices must be integers")
    if sorted(order) != list(range(n)):
        errors.append("route is not a permutation of all tomato indices")
    if times[0] < float(problem.t0.mjd2000) - 1e-9:
        errors.append("first departure is earlier than t0")
    if any(q < problem.min_tof - 1e-9 for q in tofs):
        errors.append("a flight time is below min_tof")
    if any(times[k] + tofs[k] > times[k + 1] + 1e-9 for k in range(m - 1)):
        errors.append("a transfer departs before the previous transfer arrives")
    dvs = []
    exceptions = 0
    if sorted(order) == list(range(n)):
        for k in range(m):
            dv = float(problem.compute_transfer(order[k], order[k + 1], times[k], tofs[k]))
            dvs.append(dv)
            if dv > problem.dv_threshold_exception + 1e-9:
                errors.append(f"transfer {k} exceeds exception dV: {dv:.9f}")
            elif dv > problem.dv_threshold + 1e-9:
                exceptions += 1
    if exceptions > problem.n_dv_exception:
        errors.append(f"uses {exceptions} exceptions; limit is {problem.n_dv_exception}")
    objective = times[-1] + tofs[-1]
    if objective > problem.max_time + 1e-9:
        errors.append(f"mission time {objective:.9f} exceeds t_max {problem.max_time}")

    # Cross-check the repository's own objective/constraint implementation.
    fitness = problem.fitness(x)
    if abs(float(fitness[1])) > 1e-9 or abs(float(fitness[2])) > 1e-9 \
            or abs(float(fitness[3])) > 1e-9 or float(fitness[4]) > 1e-9:
        errors.append(f"KTTSP.fitness reports constraint violations: {fitness[1:]}")
    return not errors, objective, errors, dvs, exceptions


def load_incumbent(problem: KTTSP, path: str | Path | None):
    """Load a previously validated chromosome as the search incumbent."""
    if path is None:
        return None
    incumbent_path = Path(path)
    if not incumbent_path.is_absolute():
        incumbent_path = ROOT / incumbent_path
    if not incumbent_path.is_file():
        print(f"No incumbent file found at {incumbent_path}; starting a fresh search.",
              flush=True)
        return None
    try:
        data = json.loads(incumbent_path.read_text(encoding="utf-8"))
        x = data["x"]
    except (OSError, json.JSONDecodeError, KeyError, TypeError) as exc:
        print(f"Could not read incumbent {incumbent_path}: {exc}; starting a fresh search.",
              flush=True)
        return None

    try:
        valid, objective, errors, dvs, exceptions = validate_chromosome(problem, x)
    except (IndexError, OverflowError, TypeError, ValueError) as exc:
        print(f"Ignoring malformed incumbent {incumbent_path}: {exc}", flush=True)
        return None
    if not valid:
        print(f"Ignoring invalid incumbent {incumbent_path}: {errors}", flush=True)
        return None
    n = problem.n_tomatoes
    route = [int(v) for v in x[2*n - 2:]]
    return {"route": route, "x": x, "f": objective,
            "exceptions": exceptions, "dvs": dvs}


def make_neighbor(route: list[int]) -> list[int]:
    candidate = route.copy()
    a, b = sorted(random.sample(range(len(candidate)), 2))
    op = random.choice(("swap", "reverse", "relocate"))
    if op == "swap":
        candidate[a], candidate[b] = candidate[b], candidate[a]
    elif op == "reverse":
        candidate[a:b + 1] = reversed(candidate[a:b + 1])
    else:
        node = candidate.pop(b)
        candidate.insert(a, node)
    return candidate


def print_solution_report(problem: KTTSP, route, departures, tofs, dvs):
    """Print the selected route and the physical cost of every transfer."""
    ready = float(problem.t0.mjd2000)
    total_wait = 0.0
    total_tof = 0.0
    exception_count = 0

    print("\n========== BEST VALIDATED ROUTE ==========")
    print("Tomato IDs are zero-based.")
    print("Route: " + " -> ".join(str(node) for node in route))
    print("\nStep | From->To | Wait(d) | Depart(d) | Flight(d) | Arrival(d) | Delta-v(m/s) | Type")
    print("-" * 99)

    for k, (origin, destination) in enumerate(zip(route, route[1:])):
        departure = float(departures[k])
        tof = float(tofs[k])
        dv = float(dvs[k])
        arrival = departure + tof
        waiting = max(0.0, departure - ready)
        is_exception = dv > problem.dv_threshold + 1e-9
        if is_exception:
            exception_count += 1
        total_wait += waiting
        total_tof += tof
        if is_exception:
            label = f"EXCEPTION {exception_count}/{problem.n_dv_exception}"
        else:
            label = "normal"
        print(f"{k + 1:>4} | {origin:>2}->{destination:<2} | {waiting:>7.3f} | "
              f"{departure:>9.3f} | {tof:>6.3f} | {arrival:>9.3f} | "
              f"{dv:>12.3f} | {label}")
        ready = arrival

    print("-" * 99)
    print(f"Finish time: {ready:.6f} days")
    print(f"Total flight time: {total_tof:.6f} days | Total waiting: {total_wait:.6f} days")
    print(f"Exceptions used: {exception_count}/{problem.n_dv_exception} "
          f"(normal limit {problem.dv_threshold:g} m/s, exception limit "
          f"{problem.dv_threshold_exception:g} m/s)")
    print("==========================================\n", flush=True)


def solve(args):
    """Build a route seed, search schedules, and save only a validated result."""
    instance = Path(args.instance)
    if not instance.is_absolute():
        instance = ROOT / instance
    problem = KTTSP(str(instance))
    incumbent = load_incumbent(problem, args.incumbent)
    dv, tof, tstart = load_candidate_matrices(problem.n_tomatoes)
    print("Refining sampled transfer graph and repairing missing arcs...", flush=True)
    graph, seed_route = refine_feasibility_graph(problem, dv, tof, tstart)
    if seed_route is None and incumbent is None:
        print("Could not build a static Hamilton path from the transfer graph.", flush=True)
        return 2
    if seed_route is None:
        print("No static Hamilton path found; continuing from the validated incumbent.",
              flush=True)
    generator = RouteGenerator(dv, tof, tstart, problem.dv_threshold,
                               problem.dv_threshold_exception,
                               problem.n_dv_exception)
    generator.graph = graph
    oracle = TransferOracle(problem, dv, tof, tstart, args.departure_step)
    deadline = time.monotonic() + args.seconds
    best = incumbent
    current = incumbent
    seen = {tuple(incumbent["route"])} if incumbent is not None else set()
    examined = 0
    attempts = 0
    first_route = None if incumbent is not None else seed_route
    print(f"Instance: {instance.name} | tomatoes={problem.n_tomatoes} | "
          f"t_max={problem.max_time:g} d | exceptions={problem.n_dv_exception}", flush=True)
    print(f"Sampled arcs <= dV_exception: "
          f"{int((dv <= problem.dv_threshold_exception).sum())}", flush=True)
    if incumbent is not None:
        print(f"Validated incumbent: f={incumbent['f']:.6f} d, "
              f"exceptions={incumbent['exceptions']}; search will try to improve it.",
              flush=True)

    while time.monotonic() < deadline:
        if current is None:
            route = first_route if first_route is not None else generator.one(deadline)
            first_route = None
            attempts += 1
            if route is None:
                if attempts % 20 == 0:
                    print(f"  no complete static route after {attempts} searches", flush=True)
                continue
        else:
            route = make_neighbor(current["route"])

        signature = tuple(route)
        if signature in seen:
            continue
        seen.add(signature)
        examined += 1
        impossible, static_exceptions = generator.static_violations(route)
        # Stage 2 of the multi-step decoder screens routes before the costly
        # time-dependent orbital optimization. A sampled graph edge is only a
        # feasibility hint; final truth still comes from Lambert evaluation.
        if impossible or static_exceptions > problem.n_dv_exception:
            continue
        decoded, progress, failure = schedule_route(problem, route, oracle, dv,
                                                     problem.n_dv_exception)
        if decoded is None:
            generator.report_progress(route, progress, failure)
            continue
        x, _, _ = decoded
        ok, objective, errors, dvs, exceptions = validate_chromosome(problem, x)
        if not ok:
            continue

        trial = {"route": route, "x": x, "f": objective,
                 "exceptions": exceptions, "dvs": dvs}
        if current is None:
            current = trial
            print(f"  first valid tour: f={objective:.6f} d, "
                  f"exceptions={exceptions}; exact validation passed", flush=True)
        else:
            elapsed_fraction = 1.0 - max(0.0, deadline - time.monotonic()) / args.seconds
            temperature = max(0.05, 5.0 * (1.0 - elapsed_fraction))
            delta = objective - current["f"]
            # Simulated annealing accepts some worse neighbors to escape local minima.
            if delta < 0 or random.random() < math.exp(-delta / temperature):
                current = trial
        if best is None or objective < best["f"]:
            best = trial
            print(f"  best: f={objective:.6f} d, exceptions={exceptions}, "
                  f"routes={examined}", flush=True)
        if examined % 10 == 0:
            print(f"  examined={examined} | transfer cache={len(oracle.cache)} | "
                  f"best={best['f']:.6f} d", flush=True)

    if best is None:
        print(f"No valid complete tour found in {examined} schedules. "
              f"Increase --seconds or reduce --departure-step.", flush=True)
        return 2

    ok, objective, errors, dvs, exceptions = validate_chromosome(problem, best["x"])
    if not ok:
        print("Final validation failed:", errors, flush=True)
        return 3
    n = problem.n_tomatoes
    x = [float(v) for v in best["x"][:2*n - 2]] + [int(v) for v in best["route"]]
    result = {
        "instance": str(instance), "valid": True,
        "objective_days": objective, "exceptions_used": exceptions,
        "n_tomatoes": n, "route": [int(v) for v in best["route"]],
        "departure_days": x[:n - 1], "tof_days": x[n - 1:2*n - 2],
        "delta_v_mps": dvs, "x": x,
        "method": "multi-step permutation decoding + time-dependent Lambert scheduling + randomized local search",
        "sampling": {"departure_step_days": args.departure_step,
                     "tof_samples_days": oracle.tofs},
    }
    output = Path(args.output)
    if not output.is_absolute():
        output = ROOT / output
    output.write_text(json.dumps(result, indent=2), encoding="utf-8")

    if args.submission:
        submission = [{
            "decisionVector": x,
            "problem": args.problem_id,
            "challenge": "spoc-4-keplerian-tomato-traveling-salesperson",
            "name": args.submission_name,
            "description": f"Validated time-dependent solver; objective {objective:.6f} days",
        }]
        Path(args.submission).write_text(json.dumps(submission, indent=2), encoding="utf-8")
    departures = x[:n - 1]
    tofs = x[n - 1:2*n - 2]
    print_solution_report(problem, best["route"], departures, tofs, dvs)
    print(f"Saved {output}")
    print(f"VALID | objective={objective:.6f} d | exceptions={exceptions}/"
          f"{problem.n_dv_exception} | routes examined={examined}", flush=True)
    return 0


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--instance", default="data/spoc4/kttsp/problems/easy.kttsp")
    parser.add_argument("--output", default="solution.json")
    parser.add_argument("--incumbent", default="solution.json",
                        help="optional JSON solution to validate and improve (default: solution.json)")
    parser.add_argument("--seconds", type=float, default=180.0)
    parser.add_argument("--departure-step", type=float, default=0.25)
    parser.add_argument("--seed", type=int, default=20261120)
    parser.add_argument("--submission", default=None,
                        help="optional output file in the competition submission format")
    parser.add_argument("--problem-id", default="small")
    parser.add_argument("--submission-name", default="KTTSP time-aware solver")
    args = parser.parse_args()
    if args.seconds <= 0 or args.departure_step <= 0:
        parser.error("--seconds and --departure-step must be positive")
    random.seed(args.seed)
    np.random.seed(args.seed)
    return args


if __name__ == "__main__":
    raise SystemExit(solve(parse_args()))
