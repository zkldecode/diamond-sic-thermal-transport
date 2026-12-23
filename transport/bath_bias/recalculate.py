"""Recalculate the finite-bias transport tables from the archived simulation outputs."""
import argparse
import csv
from pathlib import Path
from statistics import mean
import sys

BASE = Path(__file__).resolve().parent
sys.path.insert(0, str(BASE / "scripts"))
from transport import analyze, numeric_table
from report import summarize


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", nargs="?", type=Path, default=BASE / "recalculated")
    parser.add_argument("--plot", action="store_true", help="also write the PDF and PNG with Matplotlib")
    args = parser.parse_args()
    args.output.mkdir(exist_ok=True, parents=True)
    with (BASE/"runs.csv").open(encoding="utf-8-sig") as f:
        runs = list(csv.DictReader(f))
    records = []
    for run in runs:
        record = dict(run)
        for field in ("T0_K", "bath_dT_K", "seed", "velocity_seed", "hot_seed", "cold_seed", "mpi_ranks"):
            record[field] = int(run[field])
        for field in ("hot_set_K", "cold_set_K"):
            record[field] = float(run[field])
        folder = BASE / run["data_directory"]
        record.update(analyze(folder))
        bath = folder/"bath_temperatures.dat"
        if bath.exists():
            _, samples = numeric_table(bath)
            record["measured_hot_K"] = mean(v[1] for v in samples)
            record["measured_cold_K"] = mean(v[2] for v in samples)
        records.append(record)
    summary, fits = summarize(args.output, [250,450], records)
    if args.plot:
        from plot_bath_bias import plot
        plot(args.output, summary, fits)
    print(f"Recalculated {len(records)} trajectories across {len(summary)} conditions.")


if __name__ == "__main__":
    main()
