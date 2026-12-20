import csv
import sys
from pathlib import Path
import numpy as np

def histories(y, kind):
    if kind == "mean_force":
        return y[:, :8].T.copy(), 34000.
    a = np.arange(128)*(np.pi/64)
    h = (y[:,8:104,None]+y[:,104:200,None]*np.sin(a)-y[:,200:296,None]*np.cos(a))
    return h.reshape(len(y),-1).T.copy(), 34000/(100*np.pi)

def count(turns):

    s = []
    d3 = d5 = 0.
    for t in turns:
        s.append(t)
        while len(s) >= 3:
            r = abs(s[-3]-s[-2])
            if r > abs(s[-2]-s[-1]):
                break
            if len(s) == 3:
                d3 += .5*r**3
                d5 += .5*r**5
                del s[0]
            else:
                d3 += r**3
                d5 += r**5
                del s[-3:-1]
    for a,b in zip(s,s[1:]):
        r = abs(a-b)
        d3 += .5*r**3
        d5 += .5*r**5
    return d3, d5

def demand(h,scale):
    slopes = np.diff(h,axis=1)
    flags = slopes[:,1:]*slopes[:,:-1] < 0
    flat = (slopes==0).any(axis=1)
    ans=[]
    for x,f,isflat in zip(h,flags,flat):
        if isflat:
            x=x[np.r_[True,np.diff(x)!=0]]
            d=np.diff(x)
            f=d[1:]*d[:-1]<0
        ans.append(count([float(x[0]),*x[1:-1][f].tolist(),float(x[-1])]))
    return np.asarray(ans)/np.array([scale**3,scale**5])

def cases(h,scale):

    yield "reported", h, demand(h,scale)
    u=h[:,:-1]
    n=u.shape[1]
    t=np.arange(n+1)
    for k in range(0,n,n//8):
        v=u[:,(t+k)%n].copy(order='C')
        d=demand(v,scale)
        if k==0:
            v2=u[:,np.arange(2*n+1)%n].copy(order='C')
            delta=demand(v2,scale)-d
        yield "shift_"+str(k),v,d

    v=np.take_along_axis(u,(t+u.argmax(axis=1)[:,None])%n,axis=1)
    periodic=demand(v,scale)

    np.testing.assert_allclose(periodic,delta,rtol=2e-9,atol=1e-18)
    yield "periodic",v,periodic

def readcsv(path):
    with path.open(encoding='utf-8-sig',newline='') as f:
        return list(csv.DictReader(f))

def main(data):
    results=data/'Enhanced_Example'/'Data'/'Derived'/'Results'
    load=lambda name: np.loadtxt(results/(name+'.csv'),delimiter=',')
    expected=readcsv(data/'Peak_Decomposition'/'peak_factors.csv')
    lookup={(r['functional'],r['method'],int(r['m'])):r for r in expected}
    rows=[]
    worst=0.
    for kind in ('mean_force','fixed_point_stress'):
        ref,scale=histories(load('reference_outputs'),kind)
        assert ref.shape==(8 if kind=='mean_force' else 12288,257)
        baseline={tag:(np.ptp(h,axis=1),d) for tag,h,d in cases(ref,scale)}
        for method in dict.fromkeys(r['method'] for r in expected if r['functional']==kind):
            pred,_=histories(load(method+'_predictions'),kind)
            for tag,h,dm in cases(pred,scale):
                rr,dr=baseline[tag]
                rp=np.ptp(h,axis=1)
                assert min(rp)>0 and min(rr)>0
                for j,m in enumerate((3,5)):

                    y=dr[:,j]
                    z=dm[:,j]
                    matched=z*(rr/rp)**m
                    ir,ip,im=[int(np.argmax(a)) for a in (y,z,matched)]
                    raw=z[ip]/y[ir]
                    adj=matched[im]/y[ir]
                    regret=1-y[ip]/y[ir]
                    if tag=='reported':
                        row=lookup[kind,method,m]
                        for name,v in [('peak_ratio',raw),('range_matched_peak_ratio',adj),('regret',regret)]:
                            error=abs(float(row[name])-v)
                            worst=max(worst,error)
                            assert error < 1e-8,(kind,method,m,name,error)
                        assert ir+1==int(row['reference_index']) and ip+1==int(row['predicted_index'])
                    rows.append(dict(case=tag,functional=kind,method=method,m=m,ref_peak=y[ir],
                        ref_index=ir+1,pred_index=ip+1,raw_ratio=raw,raw_regret=regret,
                        worst_range_error=max(abs(rr-rp)/np.maximum(rr,scale/340)),
                        matched_index=im+1,matched_ratio=adj,matched_regret=1-y[im]/y[ir]))
    assert len(rows)==220
    dest=Path(__file__).resolve().with_name('P3_cycles.csv')
    with dest.open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    print('Maximum absolute discrepancy vs archived raw ratios, matched ratios and regret:',worst)
    print('case, matched >1.10, matched <0.90, raw outside [0.90,1.10], raw regret >5%, matched min, matched max')
    for tag in baseline:
        vals=[r for r in rows if r['case']==tag]
        a=np.array([r['matched_ratio'] for r in vals])
        print(tag,sum(a>1.10),sum(a<0.90),sum(abs(r['raw_ratio']-1)>.10 for r in vals),
            sum(r['raw_regret']>.05 for r in vals),a.min(),a.max())

if __name__=='__main__':
    main(Path(sys.argv[1]))
