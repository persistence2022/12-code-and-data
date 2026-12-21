from pathlib import Path
import csv
import sys
import numpy as np


def chord_fit(values, offset, count):
    quarter = count // 4
    four = values[offset + np.arange(4) * quarter]
    phase = (np.arange(count + 1) - offset) * (2 * np.pi / count)
    c = (four[0] - four[2]) / 2
    s = (four[1] - four[3]) / 2
    return four.mean(axis=0) + np.outer(np.cos(phase), c) + np.outer(np.sin(phase), s)


def analyze(inputs, forces, meta, compare):
    count = len(inputs) - 1
    assert count % 4 == 0 and forces.shape == (2 * count + 1, 8)
    half = count // 2
    first, second = forces[:count], forces[count:]
    centers = (inputs[:half] + inputs[half:count]) / 2
    np.testing.assert_allclose(centers, np.tile([50000., 0., 0.], (half, 1)), rtol=0, atol=1.e-8)
    midpoints = (second[:half] + second[half:count]) / 2
    bound = np.ptp(midpoints, axis=0) / 2
    span = np.ptp(second, axis=0)
    repeat = np.abs(first - second[:count]).max(axis=0)
    assert np.all(span > 100)
    errors, records = [], []
    for offset in range(count // 4):
        phases = offset + np.arange(4) * (count // 4)
        pair = inputs[phases[:2]] - inputs[phases[2:]]
        assert np.linalg.matrix_rank(pair) == 2
        np.testing.assert_allclose(chord_fit(inputs, offset, count), inputs, rtol=0, atol=1.e-8)
        estimate = chord_fit(first, offset, count)
        least_squares = np.linalg.lstsq(np.c_[np.ones(4), inputs[phases]/50000.],
                                        first[phases], rcond=None)[0]
        np.testing.assert_allclose(np.c_[np.ones(len(inputs)), inputs/50000.] @ least_squares,
                                   estimate, rtol=0, atol=1.e-7)
        error = np.max(np.abs(estimate - second), axis=0)
        assert np.all(error >= bound - 1.e-7)
        errors.append(error)
        for metric in compare("P1_40", "opposite_pairs", "mean_force", second, estimate, False):
            records.append(dict(**meta, start_deg=360.*offset/count, **metric,
                                peak_pass=int(.9 <= metric["peak_ratio"] <= 1.1),
                                range_pass=int(metric["worst_range_error"] <= .05),
                                location_pass=int(metric["location_regret"] <= .05)))
    bounds = [dict(**meta, bolt=i+1, span_N=span[i], midpoint_range_N=2*bound[i],
                   max_mean_phase_deg=360. * midpoints[:, i].argmax() / count,
                   min_mean_phase_deg=360. * midpoints[:, i].argmin() / count,
                   max_pair_mean_N=midpoints[:, i].max(), min_pair_mean_N=midpoints[:, i].min(),
                   quadrature_bound_N=abs(midpoints[0, i] - midpoints[count // 4, i]) / 2,
                   force_error_bound_N=bound[i], bound_over_span=bound[i]/span[i],
                   min_fit_error_N=np.min(errors, axis=0)[i], max_fit_error_N=np.max(errors, axis=0)[i],
                   max_same_phase_difference_N=repeat[i]) for i in range(8)]
    return bounds, records


def save(path, rows):
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def main(root, out):
    sys.path.insert(0, str(root / "Additional_Analyses" / "study"))
    from path_sensitivity import at_shared_coordinates, p1_inputs
    from pooled_model import compare
    data = root / "Mechanical_Models" / "Raw" / "Beam_Sampling"
    bounds, records = [], []
    for elements in (12, 24):
        for trace, responses in at_shared_coordinates(data / f"inner_beam{elements}", elements):
            for stride in (1, 2):
                meta = dict(beam_elements=elements, trace=trace, intervals_per_cycle=64 // stride)
                b, r = analyze(p1_inputs()[::stride], responses[::stride, :8], meta, compare)
                bounds.extend(b)
                records.extend(r)
    out.mkdir(parents=True, exist_ok=True)
    save(out / "opposite_phase_bounds.csv", bounds)
    save(out / "opposite_phase_fits.csv", records)


if __name__ == "__main__":
    root = Path(sys.argv[1]).resolve() if len(sys.argv) > 1 else Path(__file__).resolve().parents[2]
    out = Path(sys.argv[2]).resolve() if len(sys.argv) > 2 else Path(__file__).resolve().parent
    main(root, out)
