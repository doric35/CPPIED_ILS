from argparse import ArgumentParser
from pathlib import Path
import os, csv
import pandas as pd

parser = ArgumentParser()
parser.add_argument("-s", "--source", type=Path, required=True, help="Path to the experiments_directory.")
parser.add_argument("-t", "--target", type=Path, required=True, help="Path to target result file.")
parser.add_argument("-n", "--nruns", type=int, default=5, help="Keep the nruns last values.")
args = parser.parse_args()

HEADER = ["name","solver","length","turns","time","status"]

def read_target_results():
    results = []
    count = 1
    for directory, subdirectories, files in os.walk(args.source):
        if "results_log.csv" in files:
            filename = Path(os.path.join(directory, "results_log.csv"))
            with open(filename, 'r', newline="") as f:
                lines = list(csv.reader(f))
            results.extend(lines[-args.nruns:])
            print(count)
            count += 1
    return pd.DataFrame(results, columns = HEADER)

if __name__ == "__main__":
    res = read_target_results()
    res.columns = HEADER
    if args.target.exists():
        base = pd.read_csv(args.target)
        res = pd.concat([res, base], ignore_index=True)

    res = res.groupby("name", sort=False).tail(args.nruns)
    res.to_csv(args.target, index=False)
