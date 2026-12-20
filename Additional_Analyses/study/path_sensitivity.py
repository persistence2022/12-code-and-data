from pathlib import Path
import sys
import numpy as np
from pooled_model import demand, training, fit, bases, compare, checks, resultants, readcsv, save

TYPES = ('mean_force', 'fixed_point_stress')


def p1_inputs():
    t = np.linspace(0., 2*np.pi, 65)
    return np.column_stack((50000+30000*np.sin(t), 12000*np.cos(t)/.35,
                            9000*np.sin(t+.37)/.35))


def omitted_groups(q):
    group = np.column_stack((q[:, 0], np.sum(q[:, 1:]**2, axis=1)))
    ids = np.unique(group, axis=0)
    assert len(ids) == 9
    for i, key in enumerate(ids, 1):
        keep = np.any(group != key, axis=1)
        assert keep.sum() in (23, 26)
        even, odd = bases(q[keep])
        ev, od = [np.linalg.matrix_rank(a) for a in (even, odd)]
        assert (ev, od) == (12, 4)
        info = dict(group=i, omitted_axial_kN=key[0]/1000.,
                    omitted_moment_norm_kNm=np.sqrt(key[1])*.00035,
                    retained_states=keep.sum(), rank_even=ev, rank_odd=od,
                    condition_even=np.linalg.cond(even), condition_odd=np.linalg.cond(odd))
        yield keep, info


def assess(label, ref, pred, fields):
    assert ref.shape == pred.shape
    for kind in TYPES:
        for row in compare(label, 'pooled_hinge', kind, ref, pred, False):
            row['peak_pass'] = int(.9 <= row['peak_ratio'] <= 1.1)
            row['range_pass'] = int(row['worst_range_error'] <= .05)
            row['location_pass'] = int(row['location_regret'] <= .05)
            yield {**fields, **row}


def summarize(rows):
    out = []
    for label in ('P3_40', 'P1_40', 'P1_80'):
        for kind in TYPES:
            for exponent in (3, 5):
                subset = [r for r in rows if r['path'] == label and
                          r['functional'] == kind and r['m'] == exponent]
                assert len(subset) == 9
                low = min(subset, key=lambda r: r['peak_ratio'])
                high = max(subset, key=lambda r: r['peak_ratio'])
                out.append(dict(path=label, functional=kind, m=exponent,
                                min_peak_ratio=low['peak_ratio'], min_group=low['group'],
                                max_peak_ratio=high['peak_ratio'], max_group=high['group'],
                                peak_pass=sum(r['peak_pass'] for r in subset),
                                location_pass=sum(r['location_pass'] for r in subset),
                                range_pass=sum(r['range_pass'] for r in subset),
                                joint_pass=sum(r['joint_pass'] for r in subset),
                                min_worst_range_error=min(r['worst_range_error'] for r in subset),
                                max_worst_range_error=max(r['worst_range_error'] for r in subset),
                                max_location_regret=max(r['location_regret'] for r in subset)))
    return out


def at_shared_coordinates(directory, elements):
    rows = readcsv(directory/'endpoint_bolt_endforces.csv')
    data = np.array([[int(r['step'].split('_')[1]), int(r['bolt']), int(r['element']),
                      int(r['end']), float(r['z0_mm']), float(r['NFORCSO1']),
                      float(r['NFORCSO4']), float(r['NFORCSO5'])] for r in rows])
    order = np.lexsort((data[:, 3], data[:, 2], data[:, 1], data[:, 0]))
    ordered = data[order].reshape(129, 8, elements, 2, 8)
    assert np.all(ordered[:, :, :, :, 0] == np.arange(1, 130)[:, None, None, None])
    assert np.all(ordered[:, :, :, :, 1] == np.arange(1, 9)[None, :, None, None])
    assert np.all(ordered[:, :, :, 0, 2] == ordered[:, :, :, 1, 2])
    assert np.all(ordered[:, :, :, :, 3] == np.array([1, 2]))
    z = ordered[0, 0, :, :, 4]
    assert np.all(z[:, 1] > z[:, 0])
    np.testing.assert_allclose(z[1:, 0], z[:-1, 1])
    assert np.all(ordered[:, :, :, :, 4] == z)
    for side in (['midpoint'] if elements == 12 else ['lower', 'upper']):
        coords = np.empty((129, 8, 12, 3))
        for i, t in enumerate(-41.25 + 7.5*np.arange(12)):
            choices = np.flatnonzero((z[:, 0] <= t) & (z[:, 1] >= t))
            assert len(choices) in (1, 2)
            j = choices[-1] if side == 'upper' else choices[0]
            weight = (t-z[j, 0])/(z[j, 1]-z[j, 0])
            if side == 'midpoint':
                assert abs(weight-.5) < 1e-12
            lo = ordered[:, :, j, 0, 5:]
            hi = ordered[:, :, j, 1, 5:]
            coords[:, :, i] = (1-weight)*lo + weight*hi
        vals = coords.reshape(129, 96, 3)
        response = np.column_stack((coords[:, :, :, 0].mean(axis=2), vals[:, :, 0]/(100*np.pi),
                                    vals[:, :, 1]/(250*np.pi), vals[:, :, 2]/(250*np.pi)))
        yield side, response


def angular_peaks(values):
    n = 1024
    theta = np.arange(n) * (2*np.pi/n)
    demand_rows = []
    for i in range(0, 96, 12):
        a = values[:, i+8:i+20]
        b = values[:, i+104:i+116]
        c = values[:, i+200:i+212]
        histories = a[:, :, None] + b[:, :, None]*np.sin(theta) - c[:, :, None]*np.cos(theta)
        curves = histories.reshape(len(values), -1).T.copy()
        demand_rows.append(demand(curves, 34000/(100*np.pi))[:, 1].reshape(12, n))
    grid = np.vstack(demand_rows)
    results = {}
    for count in (128, 256, 512, 1024):
        sampled = grid[:, ::n//count]
        j, k = np.unravel_index(sampled.argmax(), sampled.shape)
        results[count] = (sampled[j, k], 1+j//12, 1+j%12, k*360./count)
    return results


def angular_contrast(info, true_peaks, predicted_peaks):
    for n, value in true_peaks.items():
        ref, ib, ix, t = value
        pred, jb, jx, s = predicted_peaks[n]
        yield {**info, 'angular_count': n, 'm': 5, 'ref_peak': ref, 'pred_peak': pred,
               'peak_ratio': pred/ref, 'ref_bolt': ib, 'ref_section': ix, 'ref_angle_deg': t,
               'pred_bolt': jb, 'pred_section': jx, 'pred_angle_deg': s,
               'peak_pass': int(.9 <= pred/ref <= 1.1)}


def consecutive_cycles(raw, ref1, prediction):
    beam = raw/'Beam_Sampling'
    baseline = resultants(beam/'inner_beam12/endpoint_bolt_sections.csv')
    assert baseline.shape == (129, 296)
    np.testing.assert_allclose(baseline[:65], ref1, rtol=0, atol=2e-10)
    reference = readcsv(raw.parent/'Derived/Computed/Beam_Sampling/connection_sampling_comparison.csv')
    domains = dict(midpoint='common_material_coords', lower='common_material_coords',
                   upper='common_upper_limit')
    extended = np.vstack((prediction, prediction[1:]))
    windows = [('cycle_1', slice(65)), ('cycle_2', slice(64, 129)), ('cycles_1_2', slice(129))]
    outcomes = []
    angular = []
    predictions = {name: angular_peaks(extended[part]) for name, part in windows}
    for count in (12, 24):
        directory = beam/f'inner_beam{count}'
        for trace, cycles in at_shared_coordinates(directory, count):
            if count == 12:
                np.testing.assert_allclose(cycles, baseline, atol=1e-5, rtol=1e-8)
            for window, part in windows:
                info = dict(beam_elements=count, trace=trace, record=window)
                block = list(assess('P1_40', cycles[part], extended[part], info))
                if window == 'cycles_1_2':
                    for row in block:
                        if row['functional'] == 'fixed_point_stress':
                            value, = [float(r[f'beam{count}']) for r in reference
                                      if r['location'] == 'inner' and r['sampling_domain'] == domains[trace]
                                      and r['quantity'] == 'fiber_D'+str(row['m'])]
                            np.testing.assert_allclose(row['ref_peak'], value, rtol=1e-10, atol=0)
                angles = list(angular_contrast(info, angular_peaks(cycles[part]), predictions[window]))
                np.testing.assert_allclose(angles[0]['peak_ratio'], block[3]['peak_ratio'], rtol=1e-11)
                angular.extend(angles)
                outcomes.extend(block)
    assert len(outcomes) == 36
    save('consecutive_cycles.csv', outcomes)
    save('angular_sensitivity.csv', angular)


def main(data):
    q, y = training(data)
    q1 = p1_inputs()
    root = data/'Mechanical_Models/Raw'
    path = data/'Enhanced_Example/Data/Derived/Results'
    q3 = np.loadtxt(path/'path_inputs.csv', delimiter=',')
    ref1 = resultants(root/'Enhanced_Reference/ray40_sections.csv')
    ref2 = resultants(root/'Enhanced_Reference/ray80_sections.csv')
    ref3 = np.loadtxt(path/'reference_outputs.csv', delimiter=',')
    model = fit(q, y)
    checks(q, y, model)
    consecutive_cycles(root, ref1, model(q1))
    folds = []
    for keep, detail in omitted_groups(q):
        reduced = fit(q[keep], y[keep])
        p = reduced(q1)
        for label, ref, pred in [('P3_40', ref3, reduced(q3)), ('P1_40', ref1, p), ('P1_80', ref2, p)]:
            folds.extend(assess(label, ref, pred, detail))
    assert len(folds) == 108
    save('group_deletions.csv', folds)
    save('group_summary.csv', summarize(folds))


if __name__ == '__main__':
    main(Path(sys.argv[1]).resolve())
