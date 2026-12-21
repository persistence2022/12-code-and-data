from pathlib import Path
import csv
import sys
import numpy as np
from path_sensitivity import p1_inputs, at_shared_coordinates
from pooled_model import fit, training, histories, compare


def evaluate(root):
    predictor = fit(*training(root))
    cycle = predictor(p1_inputs())
    fitted = np.vstack((cycle, cycle[1:]))
    frames = (("cycle_1", 0, 65), ("cycle_2", 64, 129), ("cycles_1_2", 0, 129))
    kind = "fixed_point_stress"
    rows = []
    for elements in (12, 24):
        directory = root / "Mechanical_Models" / "Raw" / "Beam_Sampling" / f"inner_beam{elements}"
        for side, responses in at_shared_coordinates(directory, elements):
            for record, first, stop in frames:
                for stride in (1, 2):
                    ref = responses[first:stop:stride]
                    pred = fitted[first:stop:stride]
                    hr, scale = histories(ref, kind)
                    hp, _ = histories(pred, kind)
                    full = np.ptp(hr, axis=1)
                    estimated = np.ptp(hp, axis=1)
                    err = np.abs(estimated - full) / np.maximum(full, scale / 340.)
                    worst = int(err.argmax())
                    assert len(err) == 96 * 128
                    for item in compare("P1_40", "pooled_hinge", kind, ref, pred, False):
                        np.testing.assert_allclose(item["worst_range_error"], err[worst])
                        rows.append(dict(beam_elements=elements, trace=side, record=record,
                                         intervals_per_cycle=64 // stride, **item,
                                         peak_pass=int(.90 <= item["peak_ratio"] <= 1.10),
                                         range_pass=int(err[worst] <= .05),
                                         location_pass=int(item["location_regret"] <= .05),
                                         points=len(err), above_range_tolerance=int((err > .05).sum()),
                                         worst_index=worst + 1, ref_span_at_worst_MPa=full[worst],
                                         pred_span_at_worst_MPa=estimated[worst]))
    return rows


def main(root, out):
    rows = evaluate(root)
    out.mkdir(exist_ok=True, parents=True)
    with (out / "temporal_sampling.csv").open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    root = Path(sys.argv[1]).resolve() if len(sys.argv) > 1 else Path(__file__).resolve().parents[2]
    out = Path(sys.argv[2]).resolve() if len(sys.argv) > 2 else Path(__file__).resolve().parent
    main(root, out)
