"""Segment stretch and pretension-cut comparisons at two decimal precisions."""
from collections import defaultdict
from decimal import Decimal as D, localcontext
from pathlib import Path
import argparse
import csv
import math


def read(path):
    with path.open(encoding='utf-8-sig', newline='') as f:
        yield from csv.DictReader(f)


def write(path, rows):
    with path.open('w', newline='', encoding='utf-8') as f:
        w = csv.DictWriter(f, fieldnames=rows[0].keys())
        w.writeheader()
        w.writerows(rows)


def records(base):
    raw = base/'Raw'
    points = {}
    for x in read(raw/'Log_Stretch'/'retained_beam_nodes.csv'):
        points[x['grid'], x['location'], x['sign'], x['node']] = x
    segments = list(read(raw/'Log_Stretch'/'segment_chords.csv'))
    assert len(points) == 832 and len(segments) == 384
    probes = {}
    control = {}
    for grid in ['enhanced_ray40', 'enhanced_ray80']:
        beam = list(read(raw/'Geometry'/(grid+'_beams.csv')))
        needed = {g[k] for g in beam for k in ('node_lower','node_upper','control_node')}
        for g in beam:
            control[grid, g['element']] = g['control_node']
        for loc in ('inner', 'outer'):
            for sign in ('positive', 'negative'):
                file = raw/'Probes'/f'{grid}_{loc}_N_{sign}_400N_nodes.csv'
                for x in read(file):
                    if x['node'] in needed:
                        probes[grid, loc, sign, x['node']] = x
    return points, probes, control, segments


def calculate(inputs, source, digits):
    points, probes, control, segments = inputs
    mixed = digits == 60
    pi = D('3.141592653589793238462643383279502884197169399375105820974944592307816406286')
    ea = 206000*(math.pi*100) if mixed else 206000*(pi*100)
    factor = math.exp(-34000/ea) if mixed else (-34000/ea).exp()
    convert = float if mixed else D
    average = math.fsum if mixed else sum
    secants = []
    grouped = defaultdict(list)
    for g in segments:
        grid, loc = g['grid'], g['location']
        cut = g['pretension_element'].lower() == 'true'
        def lengths(sign):
            nodes = points if source == 'retained' else probes
            a,b = [nodes[grid, loc, sign, g[k]] for k in ('node_lower','node_upper')]
            suffix = '0_mm' if source == 'retained' else '_mm'
            v = [D(b[k+suffix])-D(a[k+suffix])+D(b[f'U{i}_mm'])-D(a[f'U{i}_mm'])
                 for i,k in enumerate('xyz',1)]
            u = D(0)
            if cut:
                c = probes[grid, loc, sign, control[grid, g['element']]]
                assert D(c['dU1_mm']) == 0
                u = D(c['U1_mm'])
            return u, [(v[0]**2+v[1]**2+(v[2]+k*u)**2).sqrt() for k in [0,1,-1]]
        up, lp = lengths('positive')
        um, lm = lengths('negative')
        assert up == um and D(g['original_length_mm']) == D('7.5')
        actual = (convert(g['positive_SF1_N'])-convert(g['negative_SF1_N']))/800
        initial = ea/convert('7.5')*(convert(lp[0]-lm[0])/800)
        raw, adj, rev = [ea*convert((x/y).ln())/800 for x,y in zip(lp,lm)]
        row = dict(grid=grid, location=loc, bolt=int(g['bolt']), segment=int(g['segment']),
                   cut=int(cut), SF1=actual, initial=initial, uniform=initial*factor,
                   raw_log=raw, adjusted_log=adj, opposite_sign=rev)
        secants.append(row)
        grouped[grid,loc,row['bolt']].append(row)
    means = []
    for (grid, loc, bolt), subset in sorted(grouped.items()):
        assert len(subset) == 12 and sum(r['cut'] for r in subset) == 1
        mean = dict(grid=grid, location=loc, bolt=bolt)
        for k in ('SF1','initial','uniform','raw_log','adjusted_log'):
            mean[k] = average(r[k] for r in subset)/12
        mean['without_cut'] = average(r['SF1'] for r in subset if not r['cut'])/11
        means.append(mean)
    def errors(rows, names):
        for r in rows:
            for k in names:
                r[k+'_error_pct'] = 100*abs((r[k]-r['SF1'])/r['SF1'])
    errors(secants, ['initial','uniform','raw_log','adjusted_log','opposite_sign'])
    errors(means, ['initial','uniform','raw_log','adjusted_log','without_cut'])
    return secants, means


def main(root, output):
    base = root/'Mechanical_Models'
    inputs = records(base)
    output.mkdir(exist_ok=False,parents=True)
    summary = []
    for source, digits in [('retained',60),('retained',75),('probe',75)]:
        with localcontext() as ctx:
            ctx.prec = digits
            seg, means = calculate(inputs, source, digits)
            if digits == 60:
                write(output/'segment_estimates.csv', seg)
                write(output/'bolt_estimates.csv', means)
            for domain, rows, extra in [('ordinary',[r for r in seg if not r['cut']],[]),
                                        ('cut',[r for r in seg if r['cut']],['opposite_sign']),
                                        ('mean',means,['without_cut'])]:
                for k in ['initial','uniform','raw_log','adjusted_log']+extra:
                    value = max(r[k+'_error_pct'] for r in rows)
                    summary.append(dict(nodes=source,digits=digits,domain=domain,estimate=k,
                                        count=len(rows),max_error_pct=format(value,'.12g')))
    folder = base/'Derived'/'Computed'/'Log_Stretch'
    seg = list(read(folder/'segment_response.csv'))
    means = list(read(folder/'domain_response.csv'))
    for domain, rows in [('ordinary',[r for r in seg if r['pretension_element'] in ('0','false')]),
                         ('cut',[r for r in seg if r['pretension_element'] in ('1','true')]),
                         ('mean',[r for r in means if r['domain']=='twelve_original_target'])]:
        assert len(rows) == (352 if domain=='ordinary' else 32)
        value = 100*max(float(r['adjusted_log_relative_error']) for r in rows)
        summary.append(dict(nodes='probe',digits='binary64',domain=domain,estimate='adjusted_log',
                            count=len(rows),max_error_pct=format(value,'.12g')))
    write(output/'stretch_precision.csv', summary)


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output',type=Path,help='New results directory')
    parser.add_argument('--root',type=Path,default=Path(__file__).resolve().parents[1],
                        help='Parent directory of Mechanical_Models')
    args = parser.parse_args()
    main(args.root,args.output)
