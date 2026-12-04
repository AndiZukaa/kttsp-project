"""Validate the saved KTTSP solution and print its route report."""

import json

from solver import ROOT, print_solution_report, validate_chromosome
from src.kttsp_class import KTTSP


def main() -> int:
    """Run the official transfer and constraint checks for solution.json."""
    instance = ROOT / "data/spoc4/kttsp/problems/easy.kttsp"
    solution_file = ROOT / "solution.json"
    problem = KTTSP(str(instance))
    data = json.loads(solution_file.read_text(encoding="utf-8"))
    x = data["x"]
    valid, objective, errors, dvs, _exceptions = validate_chromosome(problem, x)
    if not valid:
        print("INVALID")
        for error in errors:
            print(f"- {error}")
        return 1

    print(f"VALID | total mission time: {objective:.6f} days")
    n = problem.n_tomatoes
    route = [int(v) for v in x[2*n - 2:]]
    departures = x[:n - 1]
    tofs = x[n - 1:2*n - 2]
    print_solution_report(problem, route, departures, tofs, dvs)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())