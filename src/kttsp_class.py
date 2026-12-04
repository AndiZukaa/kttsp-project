from pathlib import Path

import numpy as np
import pykep as pk

### Constants
MU_MOON = 4.904869500000000e12  # Gravitational parameter of the moon in m^3/s^2 (G*M_moon)
R_MOON = 1737.4e3  # Radius of the moon in meters


class KTTSP:
    """
    User-defined problem (UDP) class for the Keplerian Tomato Traveling Salesperson Problem (KTTSP).
    """

    def __init__(self, file_path: str, max_revs: int = 20):
        self.file_path = self._get_file_path(file_path)
        self.max_revs = max_revs
        self.t0 = None
        self.tomato_orbital_parameters = np.empty((0, 6), dtype=float)
        self._load_problem()

    def _load_problem(self):
        """Load a KTTSP instance from disk and initialize all dependent attributes."""
        if not self.file_path.exists():
            raise FileNotFoundError(f"KTTSP instance file not found: {self.file_path}")

        header = None
        orbital_rows = []
        with self.file_path.open("r", encoding="utf-8") as f:
            for raw in f:
                line = raw.strip()
                if not line or line.startswith("c"):
                    continue
                if line.startswith("p "):
                    parts = line.split()
                    if len(parts) != 8 or parts[1].lower() != "kttsp":
                        raise ValueError(f"Malformed KTTSP header line: {line}")
                    header = parts
                    continue

                parts = line.split()
                if len(parts) != 6:
                    raise ValueError(f"Expected 6 orbital parameters per tomato, got: {line}")
                orbital_rows.append([float(value) for value in parts])

        if header is None:
            raise ValueError(f"Missing 'p kttsp' header in file: {self.file_path}")
        if not orbital_rows:
            raise ValueError(f"No orbital parameter rows found in file: {self.file_path}")

        # Header format: p kttsp t0[d] min_tof[d] max_total_time[d] dv_threshold[m/s] dv_threshold_exception[m/s]
        self.t0 = pk.epoch(float(header[2])) 
        self.min_tof = float(header[3])
        self.max_time = float(header[4])
        self.dv_threshold = float(header[5])
        self.dv_threshold_exception = float(header[6])
        self.n_dv_exception = int(header[7])

        self.tomato_orbital_parameters = np.asarray(orbital_rows, dtype=float)
        self.n_tomatoes = self.tomato_orbital_parameters.shape[0]
        self.tomatoes = []
        for row in self.tomato_orbital_parameters:
            a, e, incl, raan, arg_periapsis, true_anomaly = row
            elements = [a, e, incl, raan, arg_periapsis, true_anomaly]
            tomato = pk.planet.keplerian(self.t0, elements, MU_MOON, 0.0, 0.0, 0.0)
            self.tomatoes.append(tomato)

    def _get_file_path(self, path: str | Path) -> Path:
        """Accept an absolute path or find a relative path from the project tree."""
        path = Path(path).expanduser()
        if path.is_absolute():
            if not path.exists():
                raise FileNotFoundError(f"File '{path}' does not exist.")
            return path

        for root in Path(__file__).resolve().parents:
            candidate = root / path
            if candidate.exists():
                return candidate
        raise FileNotFoundError(f"File '{path}' was not found in the project tree.")
    
    def _read_solution(self, file_path: str | Path):
        """Read a .sol solution file and return a chromosome compatible with ``fitness``."""
        solution_path = self._get_file_path(file_path)
        if not solution_path.exists():
            raise FileNotFoundError(f"KTTSP solution file not found: {solution_path}")

        raw_values = []
        with solution_path.open("r", encoding="utf-8") as f:
            for raw in f:
                line = raw.strip()
                if not line or line.startswith("c"):
                    continue
                for token in line.split():
                    raw_values.append(float(token))

        expected_len = 3 * self.n_tomatoes - 2
        if len(raw_values) != expected_len:
            raise ValueError(
                f"Malformed solution file: expected {expected_len} values for "
                f"n_tomatoes={self.n_tomatoes}, got {len(raw_values)}"
            )

        split_a = self.n_tomatoes - 1
        split_b = 2 * self.n_tomatoes - 2

        times = raw_values[:split_a]
        tofs = raw_values[split_a:split_b]
        order_values = raw_values[split_b:]

        order = []
        for value in order_values:
            idx = int(round(value))
            if abs(value - idx) > 1e-9:
                raise ValueError(f"Order value is not an integer: {value}")
            if idx < 0 or idx >= self.n_tomatoes:
                raise ValueError(
                    f"Order value out of range [0, {self.n_tomatoes - 1}]: {idx}"
                )
            order.append(idx)

        return times + tofs + order

    def get_bounds(self):
        """Return lower and upper bounds in chromosome order."""
        n = self.n_tomatoes
        lower = [0] * (n - 1) + [self.min_tof] * (n - 1) + [0] * n
        upper = [self.max_time] * (2 * n - 2) + [n - 1] * n
        return lower, upper

    def fitness(self, x):
        """Return mission time followed by permutation, DV, timing and exception constraints."""
        times = x[:self.n_tomatoes - 1]
        tofs = x[self.n_tomatoes - 1:2 * self.n_tomatoes - 2]
        order = x[2 * self.n_tomatoes - 2:]
        
        permutation_constraint = len(set(map(int, order))) - self.n_tomatoes
        time_counter = 0
        dv_counter = 0
        dv_exception_counter = 0
        
        for i in range(self.n_tomatoes - 1):
            dv = self.compute_transfer(int(order[i]), int(order[i + 1]), times[i], tofs[i])
            if dv <= self.dv_threshold_exception + 1e-6:
                dv_counter += 1
            if self.dv_threshold < dv <= self.dv_threshold_exception + 1e-6:
                dv_exception_counter += 1
            if i < self.n_tomatoes - 2 and times[i] + tofs[i] <= (times[i + 1] + 1e-6):
                time_counter += 1
                
        total_time = times[-1] + tofs[-1]
        dv_constraint = dv_counter - (self.n_tomatoes - 1)
        dv_exception_constraint = dv_exception_counter - self.n_dv_exception
        time_constraint = time_counter - (self.n_tomatoes - 2)
        
        return [total_time, permutation_constraint, dv_constraint,
                time_constraint, dv_exception_constraint]

    def compute_transfer(self, i_from: int, i_to: int, t_start: float, tof: float):
        """Compute the two-impulse Delta-v using Lambert transfer solutions."""
        tof_sec = tof * pk.DAY2SEC
        r_i, v_i = self.tomatoes[i_from].eph(t_start)
        r_j, v_j = self.tomatoes[i_to].eph(t_start + tof)

        best_dv = float('inf')
        # Evaluate both Lambert transfer directions; keep the lower two-impulse Delta-v.
        for cw in (False, True):
            try:
                lambert_solution = pk.lambert_problem(r_i, r_j, tof_sec, MU_MOON, cw, self.max_revs)
            except Exception:
                continue
            for v1, v2 in zip(lambert_solution.get_v1(), lambert_solution.get_v2()):
                delta_v_i = np.linalg.norm(np.array(v1) - np.array(v_i))
                delta_v_j = np.linalg.norm(np.array(v2) - np.array(v_j))
                total_dv = delta_v_i + delta_v_j
                if total_dv < best_dv:
                    best_dv = total_dv
        return best_dv

    # These methods expose the problem through the PyKEP/PaGMO UDP interface.
    def get_nobj(self):
        return 1
        
    def get_nix(self):
        return self.n_tomatoes

    def get_nec(self):
        return 3

    def get_nic(self):
        return 1

    def example(self):
        return self._read_solution("data/spoc4/kttsp/examples/easy.sol")