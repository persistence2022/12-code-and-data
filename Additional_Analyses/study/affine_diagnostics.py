import argparse
import csv
import sys
from pathlib import Path

import numpy as np
from scipy.io import loadmat
from scipy.optimize import linprog


def write_csv(folder, filename, rows, precision=".13g"):
    def value(v):
        return format(v, precision) if isinstance(v, (float, np.floating)) else v

    with (folder / filename).open("w", newline="", encoding="utf-8") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(rows[0].keys())
        for row in rows:
            writer.writerow(value(row[k]) for k in rows[0])


def force_cases(raw, inner, resultants, readcsv):
    yield "inner", inner[:, :8]
    outer = raw / "Beam_Sampling/outer_beam12/endpoint_bolt_sections.csv"
    yield "outer", resultants(outer)[:, :8]
    t = np.arange(129) * np.pi / 32
    expected = np.c_[50000 + 30000 * np.sin(t), 12e6 * np.cos(t), 9e6 * np.sin(t + .37)]
    for name in ("default_uniform", "default_preload_15percent", "default_plate45_beam110"):
        records = readcsv(raw / "Prestress_Geometry" / (name + "_path_endpoint.csv"))
        last = {r["step"]: r for r in records}
        rows = [last[f"Load_{j:03d}"] for j in range(1, 130)]
        loads = [[float(r[k]) for k in ("N_N", "Mx_Nmm", "My_Nmm")] for r in rows]
        np.testing.assert_allclose(loads, expected, rtol=1e-6, atol=.001)
        yield name, np.array([[float(r[f"bolt_{j}_N"]) for j in range(1, 9)] for r in rows])


def minimax(X, observed):
    y = observed - observed.mean()
    c = np.array([0., 0., 0., 1.])
    A = np.c_[np.vstack([X, -X]), -np.ones(2 * len(X))]
    b = np.r_[y, -y]
    fit = linprog(c, A, b, bounds=[(None, None)] * 4, method="highs")
    if not fit.success:
        raise ArithmeticError(fit.message)
    dual = fit.ineqlin.marginals
    np.testing.assert_allclose(A.T @ dual, c, atol=1e-7)
    np.testing.assert_allclose([np.max(abs(X @ fit.x[:3] - y)), b @ dual],
                               fit.fun, atol=1e-5, rtol=1e-9)
    if dual.max() > 1e-7:
        raise ArithmeticError("Dual infeasibility")
    return fit.fun, y - X @ fit.x[:3]


def active_phases(case, X, observed, rho, residuals):
    active = np.flatnonzero(np.abs(residuals) >= rho - 1e-5)
    signs = np.array([1., -1., 1., -1.])
    np.testing.assert_array_equal(np.sign(residuals[active]), signs)
    K = np.c_[X[active], signs]
    weights = np.linalg.solve(K.T, [0., 0., 0., 1.])
    parameters = np.linalg.solve(K, observed[active])
    np.testing.assert_allclose(X[active].T @ weights, 0., atol=1e-12)
    np.testing.assert_allclose(np.linalg.norm(weights, ord=1), 1., atol=1e-12, rtol=0)
    residual = observed - X @ parameters[:3]
    lower = abs(weights @ observed[active])
    upper = np.max(abs(residual))
    np.testing.assert_allclose([lower, upper, parameters[3]], rho, atol=1e-6, rtol=0)
    for j, sign, weight in zip(active, signs, weights):
        yield dict(case=case, bolt=4, sample_index=j, phase_deg=j * 5.625,
                   force_N=observed[j], residual_sign=int(sign), weight=weight,
                   intercept_N=parameters[0], sin_N=parameters[1], cos_N=parameters[2],
                   residual_N=residual[j], lower_bound_N=lower, upper_bound_N=upper,
                   minimax_N=rho)


def peak_rows(reference, estimate, demand):
    dr, dp = demand(reference, 34000.), demand(estimate, 34000.)
    span = np.ptp(reference, axis=1)
    error = np.max(abs(np.ptp(estimate, axis=1) - span) / np.maximum(span, 100.))
    for k, m in enumerate((3, 5)):
        i, j = dr[:, k].argmax(), dp[:, k].argmax()
        ratio = dp[j, k] / dr[i, k]
        regret = 1 - dr[j, k] / dr[i, k]
        acceptable = .9 <= ratio <= 1.1
        yield dict(m=m, reference_peak=dr[i, k], predicted_peak=dp[j, k], peak_ratio=ratio,
                   reference_bolt=i + 1, predicted_bolt=j + 1, peak_pass=int(acceptable),
                   location_match=int(i == j), worst_range_error=error, location_regret=regret,
                   joint_pass=int(acceptable and error <= .05 and regret <= .05))


def repeating(block):
    u = block[:, :64]
    idx = (u.argmax(axis=1)[:, None] + np.arange(65)) % 64
    return np.take_along_axis(u, idx, axis=1)


def phase_analysis(cases, output, demand):
    limits, phases, shifts, certificates = [], [], [], []
    t = np.arange(65) * np.pi / 32
    X = np.c_[np.ones(65), np.sin(t), np.cos(t)]
    for case, forces in cases:
        if forces.shape != (129, 8):
            raise ValueError(case)
        first, second = forces[:64], forces[64:]
        mids = (second[:32] + second[32:64]) / 2
        for i in range(8):
            span = np.ptp(second[:, i])
            bound = np.ptp(mids[:, i]) / 2
            rho, residuals = minimax(X, second[:, i])
            if i == 3:
                certificates.extend(active_phases(case, X, second[:, i], rho, residuals))
            if rho + 1e-5 < bound:
                raise ArithmeticError("Inconsistent lower bound")
            limits.append(dict(case=case, bolt=i + 1, span_N=span, pair_bound_N=bound,
                               minimax_N=rho, bound_over_span=bound / span,
                               minimax_over_span=rho / span, bound_over_minimax=bound / rho))
        for j in range(16):
            idx = j + 16 * np.arange(4)
            estimate = X @ np.linalg.lstsq(X[idx], first[idx], rcond=None)[0]
            pair = abs(mids[j] - mids[j + 16]) / 2
            for window, ref, pred in (("finite", second.T, estimate.T),
                                      ("repeating", repeating(second.T), repeating(estimate.T))):
                for row in peak_rows(ref, pred, demand):
                    phases.append(dict(case=case, window=window, start_deg=j * 5.625, **row,
                                       two_pair_bound_N=pair[row["reference_bolt"] - 1]))
            if case == "inner":
                for offset in range(64):
                    order = (offset + np.arange(65)) % 64
                    for row in peak_rows(second[order].T, estimate[order].T, demand):
                        shifts.append(dict(shift_deg=offset * 5.625, start_deg=j * 5.625, **row))
    write_csv(output, "affine_limits.csv", limits)
    write_csv(output, "affine_certificates.csv", certificates, ".17g")
    write_csv(output, "phase_designs.csv", phases)
    write_csv(output, "window_shifts.csv", shifts)


def section_analysis(data, output, inner, resultants, demand, histories):
    def field(y):
        h, scale = histories(y, "fixed_point_stress")
        return demand(h, scale).reshape(8, 12, 128, 2)

    def peak(d, trim, k):
        a = d[:, trim:12 - trim, :, k]
        i, j, p = np.unravel_index(a.argmax(), a.shape)
        return a[i, j, p], i + 1, j + trim + 1, p * 360 / 128

    rows = []
    p3 = resultants(data / "Enhanced_Example/Data/Raw/Primary_Path/section_resultants.csv")
    folder = data / "Additional_Analyses/study/histories"
    for path, observed in (("P1", inner[:65]), ("P3", p3)):
        estimate = np.loadtxt(folder / f"{path}_pooled_hinge.csv", delimiter=",")
        if estimate.shape != observed.shape:
            raise ValueError(path)
        ref, pred = field(observed), field(estimate)
        for trim in (0, 1):
            for k, m in enumerate((3, 5)):
                r, rb, rs, ra = peak(ref, trim, k)
                p, pb, ps, pa = peak(pred, trim, k)
                rows.append(dict(path=path, first_section=1 + trim, last_section=12 - trim,
                                 m=m, reference_peak=r, predicted_peak=p, peak_ratio=p / r,
                                 reference_bolt=rb, reference_section=rs, reference_angle_deg=ra,
                                 predicted_bolt=pb, predicted_section=ps, predicted_angle_deg=pa,
                                 reference_drop=1 - r / ref[:, :, :, k].max()))
    write_csv(output, "section_domains.csv", rows)


def pressure_analysis(data, output, readcsv):
    folder = data / "Enhanced_Example/Physical_Fields/Raw"
    coords = np.loadtxt(folder / "contact_geometry.csv", delimiter=",", skiprows=1)
    area = coords[:, 3]
    diagnostics = readcsv(folder / "path_257_endpoint_diagnostics.csv")
    force = np.array([abs(float(r["upper_contact_force_z_N"])) for r in diagnostics])
    rows = []
    for source, name, skip in (("probe", "local_contact_fields", 1), ("P3", "path_257_fields", 0)):
        mat = loadmat(folder / (name + ".mat"), variable_names=["CPRESS_MPa", "q_N_Nmm_Nmm"])
        pressure, loads = mat["CPRESS_MPa"][skip:], mat["q_N_Nmm_Nmm"][skip:]
        support = (pressure > 1e-4) @ area
        weight = pressure * area
        total = weight.sum(axis=1)
        xy = (weight @ coords[:, 1:3]) / total[:, None]
        radius = np.linalg.norm(xy, axis=1)
        if source == "probe":
            lo, hi = support.min(), support.max()
        else:
            q = [[float(r[k]) for k in ("N_N", "Mx_Nmm", "My_Nmm")] for r in diagnostics]
            np.testing.assert_allclose(loads, q, atol=1e-5, rtol=1e-9)
        for i, a in enumerate(support):
            f = force[i] if source == "P3" else None
            rows.append(dict(source=source, endpoint=i + 1, area_mm2=a, centroid_x_mm=xy[i, 0],
                             centroid_y_mm=xy[i, 1], radius_mm=radius[i], integrated_force_N=total[i],
                             contact_force_N=f, relative_error=abs(total[i] / f - 1) if f else None,
                             within_probe_area=int(lo <= a <= hi),
                             N_N=loads[i, 0], Mx_Nmm=loads[i, 1], My_Nmm=loads[i, 2]))
    write_csv(output, "pressure_centroids.csv", rows)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("data_root", type=Path)
    parser.add_argument("output_dir", type=Path, nargs="?", default=Path(__file__).resolve().parent)
    args = parser.parse_args()
    data, output = args.data_root.resolve(), args.output_dir.resolve()
    sys.path.insert(0, str(data / "Additional_Analyses"))
    from P3_cycles import demand, histories, readcsv
    from section_response import resultants
    output.mkdir(parents=True, exist_ok=True)
    raw = data / "Mechanical_Models/Raw"
    inner = resultants(raw / "Beam_Sampling/inner_beam12/endpoint_bolt_sections.csv")
    cases = force_cases(raw, inner, resultants, readcsv)
    phase_analysis(cases, output, demand)
    section_analysis(data, output, inner, resultants, demand, histories)
    pressure_analysis(data, output, readcsv)


if __name__ == "__main__":
    main()
