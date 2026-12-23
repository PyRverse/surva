"""Do Surva and R give the same p-values when the samples come in another order?

Usage: python reference/false_positives_orders.py <new-file.json> [other orders]

Reads the data sets in which Surva and R disagreed in docs/false-positives-results.json. Both
tools fit one surrogate to each of them in the original and in 20 other sample orders. The file
describes the feature that the surrogate copies. Rscript with sva 3.60.0 must be on PATH.
"""

import json
import subprocess
import sys
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from false_positives import FEATURES, simulate, test_group

from surva import sva

ROOT = Path(__file__).resolve().parents[1]


def fit_one(data, model):
    try:
        sv = sva(data, model, n_sv=1).sv
        return test_group(data, model, sv), sv
    except ValueError as exc:
        return str(exc), None


def left_over(feature, sv):
    """Share of a feature's standard deviation that the surrogate does not explain."""
    centred = feature - feature.mean()
    basis = np.linalg.qr(np.column_stack((np.ones(len(sv)), sv)))[0]
    rest = centred - basis @ (basis.T @ centred)
    return float(np.linalg.norm(rest) / np.linalg.norm(centred))


def spread(values):
    return {"in_original_order": float(values[0]), "lowest": float(values.min()),
            "highest": float(values.max())}


def main(output, count=20):
    archive = json.loads((ROOT / "docs/false-positives-results.json").read_text())
    tasks = [(p["scenario"], p["data_set"]) for p in archive["R_subset"]["problems"]]
    found, own = [], []
    with TemporaryDirectory() as folder:
        folder = Path(folder)
        lines = []
        for number, (scenario, i) in enumerate(tasks):
            data, model, _ = simulate(scenario, i)
            rng = np.random.default_rng([310846, number])
            orders = [np.arange(len(model))] + [rng.permutation(len(model)) for _ in range(count)]
            np.array(orders, dtype=np.int32).tofile(folder / f"{number}.orders")
            data.ravel(order="F").tofile(folder / f"{number}.bin")
            lines.append(f"{number} {len(model)} {len(orders)}\n")
            own.append([fit_one(data[:, order], model[order]) for order in orders])
        (folder / "tasks.txt").write_text("".join(lines))
        script = Path(__file__).with_suffix(".R")
        subprocess.run(["Rscript", "--vanilla", script, folder], check=True)
        for number, (scenario, i) in enumerate(tasks):
            table = np.fromfile(folder / f"{number}.out").reshape(-1, FEATURES)
            case = {"scenario": scenario, "data_set": i}
            if any(isinstance(p, str) for p, _ in own[number]):
                case["surva"] = sorted({p for p, _ in own[number] if isinstance(p, str)})
                case["surva_errors"] = sum(isinstance(p, str) for p, _ in own[number])
                case["R_largest_change"] = float(np.max(np.abs(table[1:] - table[0])))
            else:
                values = np.array([p for p, _ in own[number]])
                difference = np.abs(values[0] - table[0])
                data, _, _ = simulate(scenario, i)
                sv = own[number][0][1]
                rest = [left_over(feature, sv) for feature in data]
                feature = int(np.argmin(rest))
                others = np.delete(np.arange(FEATURES), feature)
                case |= {"feature": feature, "left_over": rest[feature],
                         "surva": spread(values[:, feature]), "R": spread(table[:, feature]),
                         "largest_difference_of_other_features": float(difference[others].max())}
            found.append(case)
    with Path(output).open("x") as stream:
        stream.write(json.dumps({"R": "4.6.1", "sva": "3.60.0", "other_orders": count,
                                 "data_sets": found}, indent=1) + "\n")


if __name__ == "__main__":
    main(sys.argv[1], *map(int, sys.argv[2:]))
