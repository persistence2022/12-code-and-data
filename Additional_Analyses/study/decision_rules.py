from pathlib import Path
from itertools import combinations
import csv
import sys
import numpy as np


def write_table(folder, name, rows):
    with (folder / name).open("w", encoding="utf-8", newline="") as stream:
        table = csv.DictWriter(stream, list(rows[0]), lineterminator="\n")
        table.writeheader()
        table.writerows(rows)


def inputs(root):
    t = np.linspace(0, 4 * np.pi, 129)
    p1 = np.array([50 + 30*np.sin(t), 12*np.cos(t)/.35, 9*np.sin(t+.37)/.35])
    p2 = np.array([50 + 20*np.sin(t+.3) + 5*np.sin(2*t),
                   (10*np.cos(t) + 2*np.cos(3*t))/.35, 11*np.sin(2*t+.47)/.35])
    p3 = np.loadtxt(root / "Enhanced_Example/Data/Derived/Results/path_inputs.csv",
                    delimiter=",").T / 1000
    return {"P1": p1, "P2": p2, "P3": p3}


def shortfalls(root):
    paths = inputs(root)
    plane = paths["P1"][:, [16, 32]] - paths["P1"][:, :1]
    axes = np.eye(3)
    starting = {"none": axes[:, :0], "axial": axes[:, :1], "P1_pair": plane}
    rows = []
    for name, h in paths.items():
        dh = h - h[:, :1]
        for label, q in starting.items():
            augmented = np.column_stack((q, dh))
            known = int(np.linalg.matrix_rank(q)) if q.size else 0
            joint = int(np.linalg.matrix_rank(augmented))
            added = joint - known
            n_axes = next(k for k in range(added, 4) for ix in combinations(range(3), k)
                          if np.linalg.matrix_rank(np.column_stack((q, axes[:, ix]))) ==
                          np.linalg.matrix_rank(np.column_stack((augmented, axes[:, ix]))))
            rows.append(dict(path=name, existing=label, full_rank=int(np.linalg.matrix_rank(h)),
                             increment_rank=int(np.linalg.matrix_rank(dh)), existing_rank=known,
                             combined_rank=joint, min_added_free=added, min_added_axis_only=n_axes))
    return rows


def paired_margins(folder):
    with (folder / "angular_sensitivity.csv").open(encoding="utf-8-sig") as stream:
        rows = list(csv.DictReader(stream))
    result = []
    for coarse in rows:
        if coarse["beam_elements"] != "12":
            continue
        keys = ("record", "angular_count", "m")
        fine = [r for r in rows if r["beam_elements"] == "24" and
                all(r[k] == coarse[k] for k in keys)]
        if sorted(r["trace"] for r in fine) != ["lower", "upper"]:
            raise ValueError("Expected the lower and upper traces at the same sections.")
        pred = float(coarse["pred_peak"])
        if any(float(r["pred_peak"]) != pred for r in fine):
            raise ValueError("Predictions must be fixed within each comparison.")
        base = float(coarse["ref_peak"])
        lower = next(float(r["ref_peak"]) for r in fine if r["trace"] == "lower")
        upper = next(float(r["ref_peak"]) for r in fine if r["trace"] == "upper")
        r12 = pred/base
        delta = (base-lower)/lower
        dmin, dmax = .90/r12-1, 1.10/r12-1
        pred_min = .90*max(base, lower, upper)
        pred_max = 1.10*min(base, lower, upper)
        result.append(dict(record=coarse["record"], angles=coarse["angular_count"], m=coarse["m"],
                           predicted=pred, D12=base, D24_lower=lower, D24_upper=upper, R12=r12,
                           R24_lower=pred/lower, R24_upper=pred/upper, delta_lower_pct=100*delta,
                           delta_min_pct=100*dmin, delta_max_pct=100*dmax,
                           accepted_pred_min=pred_min, accepted_pred_max=pred_max,
                           all_references_pass=int(pred_min <= pred <= pred_max)))
    return result


if __name__ == "__main__":
    folder = Path(__file__).resolve().parent
    root = Path(sys.argv[1]).resolve() if len(sys.argv) > 1 else folder.parents[1]
    write_table(folder, "probe_shortfall.csv", shortfalls(root))
    write_table(folder, "peak_margins.csv", paired_margins(folder))
