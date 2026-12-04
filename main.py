"""Run the SpOC4 KTTSP time-aware optimizer."""

from solver import parse_args, solve

if __name__ == "__main__":
    raise SystemExit(solve(parse_args()))
