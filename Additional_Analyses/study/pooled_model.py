from pathlib import Path
import sys
import csv
import numpy as np

module_dir = Path(__file__).resolve().parent.parent
if not (module_dir / "P3_cycles.py").exists():
    module_dir = module_dir / "Additional_Analyses"
sys.path.insert(0, str(module_dir))
from P3_cycles import demand, histories, readcsv
from section_response import resultants

OUTPUT = Path(__file__).resolve().parent
ANGLES = np.arange(8) * (np.pi / 4)
C = np.cos(ANGLES)[None, :, None]
S = np.sin(ANGLES)[None, :, None]
KNOTS = (0., .5, 1., 1.5)


def save(name, rows):
    with (OUTPUT / name).open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)


def training(data):
    root = data / "Enhanced_Example/Data/Raw/Training"
    rows = readcsv(root / "load_frames.csv")[:27]
    q = np.array([[float(r["N_N"]),float(r["Mx_Nmm"])/350,
                   float(r["My_Nmm"])/350] for r in rows])
    assert len(np.unique(q, axis=0)) == 27
    y = resultants(root / "section_resultants.csv")[:27]
    return q, y


def local_inputs(q):
    a,b,c = q.T / 1e5
    n = np.repeat(a,8)
    x = (b[:,None]*S[0,:,0] - c[:,None]*C[0,:,0]).ravel()
    z = (b[:,None]*C[0,:,0] + c[:,None]*S[0,:,0]).ravel()
    return n, x, z


def local_outputs(y):
    f = y[:,:8].reshape(-1,1)
    axial, m1, m2 = [a.reshape(-1,8,12) for a in np.split(y[:,8:],3,axis=1)]
    radial = m1*S - m2*C
    circumferential = m1*C + m2*S
    return (np.column_stack((f,axial.reshape(-1,12),radial.reshape(-1,12))),
            circumferential.reshape(-1,12))


def to_global(b,c):
    f = b[:,0].reshape(-1,8)
    axial = b[:,1:13].reshape(-1,96)
    radial = b[:,13:].reshape(-1,8,12)
    circumferential = c.reshape(-1,8,12)
    m1 = radial*S + circumferential*C
    m2 = -radial*C + circumferential*S
    return np.column_stack((f,axial,m1.reshape(-1,96),m2.reshape(-1,96)))


def bases(q,hinge=True):
    n,x,z = local_inputs(q)
    u = n + 2*x
    h = lambda a: np.maximum(u-a,0.)
    even = [np.ones_like(n),n,x,n**2,n*x,x**2,z**2]
    odd = [z,z*n,z*x]
    if hinge:
        even.extend([h(a)**2 for a in KNOTS])
        even.append(z**2*h(0.))
        odd.append(z*h(0.))
    return np.column_stack(even),np.column_stack(odd)


def fit(q,y,hinge=True):
    response = local_outputs(y)
    np.testing.assert_allclose(to_global(*response), y, atol=1e-12)
    coeff = []
    for A,v in zip(bases(q,hinge),response):
        B,_,rank,_ = np.linalg.lstsq(A,v,rcond=None)
        assert rank == A.shape[1]
        coeff.append(B)
    def predict(qnew):
        return to_global(*(A@B for A,B in zip(bases(qnew,hinge),coeff)))
    return predict


def global_quad(q,y):
    def features(q):
        a,b,c = q.T / 1e5
        return np.column_stack([np.ones(len(q)),a,b,c,a**2,b**2,c**2,a*b,a*c,b*c])
    coeff = np.linalg.lstsq(features(q),y,rcond=None)[0]
    return lambda qnew: features(qnew)@coeff


def trilinear(q,y):
    def predict(qnew):
        delta = (qnew[:,None,:]-q[None,:,:])/np.array([50000.,48000.,48000.])
        weights = np.maximum(0,1-abs(delta)).prod(axis=2)
        np.testing.assert_allclose(weights.sum(axis=1),1.)
        return weights@y
    return predict


def grouped_diagnostic(q,y):

    groups = np.column_stack((q[:,0],np.sum(q[:,1:]**2,axis=1)))
    rows = []
    for mode in [False,True]:
        pred = np.zeros_like(y)
        ids = np.unique(groups,axis=0)
        assert len(ids)==9
        for gid in ids:
            test = (groups==gid).all(axis=1)
            pred[test] = fit(q[~test],y[~test],mode)(q[test])
        d = pred-y
        k = d[:,8:].reshape(-1,3,96)
        rows.append(dict(hinge=int(mode), force_rmse_N=np.mean(d[:,:8]**2)**.5,
             axial_rmse_MPa=np.mean(k[:,0]**2)**.5,
             stress_rmse_MPa=np.mean(k[:,0]**2 + .5*(k[:,1]**2+k[:,2]**2))**.5))
    return rows


def compare(path,name,kind,ref,pred,periodic):
    def convert(response):
        h,scale = histories(response,kind)
        if periodic:

            u = h[:,:-1]
            h = np.take_along_axis(u,(u.argmax(axis=1)[:,None]+np.arange(h.shape[1]))%u.shape[1],axis=1)
        return np.ptp(h,axis=1), demand(h,scale), scale
    rr,dr,scale = convert(ref)
    rp,dp,_ = convert(pred)
    err = abs(rp-rr)/np.maximum(rr,scale/340.)
    rows = []
    for j,m in enumerate((3,5)):
        ir,ip = dr[:,j].argmax(),dp[:,j].argmax()
        ratio = dp[ip,j] / dr[ir,j]
        loss = 1-dr[ip,j]/dr[ir,j]
        rows.append(dict(path=path,model=name,functional=kind,window="repeating" if periodic else "finite",m=m,
             ref_peak=dr[ir,j],pred_peak=dp[ip,j],peak_ratio=ratio,
             worst_range_error=err.max(),at_peak_range_error=err[ir],median_range_error=np.median(err),
             ref_index=ir+1,pred_index=ip+1,location_regret=loss,
             joint_pass=int(err.max()<=.05 and .9<=ratio<=1.1 and loss<=.05)))
    return rows


def checks(q,y,predict):


    p = predict(q)
    area = np.pi*100.
    np.testing.assert_allclose(p[:,:8], p[:,8:104].reshape(-1,8,12).mean(2)*area,
                                rtol=1e-11,atol=1e-8)


    c, s = np.cos(np.pi/4), np.sin(np.pi/4)
    qrot = q @ np.array([[1.,0.,0.],[0.,c,s],[0.,-s,c]])
    for before,after in zip(local_outputs(p),local_outputs(predict(qrot))):
        shift = np.roll(before.reshape(len(q),8,-1),1,axis=1)
        np.testing.assert_allclose(shift,after.reshape(len(q),8,-1),rtol=1e-11,atol=1e-8)

    even,odd = local_outputs(y)
    for a in (np.pi/7, -np.pi/4):
        theta = ANGLES[None,:,None]
        lhs = y[:,8:104] + np.sin(a)*y[:,104:200] - np.cos(a)*y[:,200:296]
        rhs = even[:,1:13].reshape(-1,8,12) + even[:,13:].reshape(-1,8,12)*np.cos(a-theta)
        rhs += odd.reshape(-1,8,12)*np.sin(a-theta)
        np.testing.assert_allclose(lhs,rhs.reshape(-1,96),rtol=1e-12,atol=1e-10)


def screen(q,y):
    """Replay the exploratory comparisons on the calibration grid only.

    All scores are from the outermost positive-z section of each bolt (or the
    mean force). These are selection diagnostics, not validation statistics.
    """
    n,x,z = local_inputs(q)
    u = n + 2*x
    one = np.ones_like(n)
    linear = [one,n,x,z*z]
    quadratic = [one,n,x,n*n,n*x,x*x,z*z]
    transverse = [z,z*n,z*x]
    groups = np.column_stack((q[:,0],np.sum(q[:,1:]**2,axis=1)))
    ids = np.repeat(np.unique(groups,axis=0,return_inverse=True)[1].ravel(),8)
    even,odd = local_outputs(y)
    target = np.column_stack((even[:,0], even[:,-1], odd[:,-1]))

    def score(features):
        A = np.column_stack(features)
        pred = np.zeros_like(target)
        for gid in range(9):
            it = ids==gid
            pred[it] = A[it] @ np.linalg.lstsq(A[~it],target[~it],rcond=None)[0]
        return np.sqrt(np.mean((pred-target)**2,axis=0))

    rows = []
    for knot in np.arange(12)/10.:
        h = np.maximum(0.,u-knot)
        plus = np.maximum(0.,u)
        common = [np.maximum(0.,u-d)**2 for d in KNOTS]+[z*z*plus]

        candidates = {
           "L+h2":linear+[h*h],
           "L+h2+z2h":linear+[h*h,z*z*h],
           "Q+h2+z2h":quadratic+[h*h,z*z*h],
           "Q+h2+z2h+h3":quadratic+[h*h,z*z*h,h**3],
           "L+h2+z2h+h3":linear+[h*h,z*z*h,h**3],
           "Q+h+h2+z2h":quadratic+[h,h*h,z*z*h],
           "L+h+h2+z2h":linear+[h,h*h,z*z*h],
           "Q+h2+z2h+nh2":quadratic+[h*h,z*z*h,h*h*n],
           "Q+h2+z2h+uh2":quadratic+[h*h,z*z*h,h*h*u],
        }
        if knot==0:
            candidates.update(Q=quadratic,Q_multi=quadratic+common,L_multi=linear+common)
        for tag,features in candidates.items():
            rmse = score(features)
            rows.append(dict(family="even",features=tag,knot=knot if "+" in tag else "",
                             force_rmse_N=rmse[0],cosine_rmse_MPa=rmse[1],sine_rmse_MPa=""))
    for tag,features in {
        "T":transverse, "T+cubic":transverse+[z*n*n,z*n*x,z*x*x,z**3],
        "T+z_positive_u":transverse+[z*plus], "T+znx+z3":transverse+[z*n*x,z**3],
        "T+znx":transverse+[z*n*x],
    }.items():
        rows.append(dict(family="odd",features=tag,knot="",force_rmse_N="",
                         cosine_rmse_MPa="",sine_rmse_MPa=score(features)[2]))
    save("training_screen.csv",rows)


def main(data):
    q,y = training(data)
    models = {"global_quadratic":global_quad(q,y),"trilinear":trilinear(q,y),
              "pooled_quadratic":fit(q,y,False),"pooled_hinge":fit(q,y,True)}
    checks(q,y,models["pooled_hinge"])
    screen(q,y)
    rows = grouped_diagnostic(q,y)
    print('Grouped error diagnostics saved in grouped_diagnostic.csv.')
    save("grouped_diagnostic.csv",rows)
    folder = data/"Enhanced_Example/Data/Derived/Results"
    q3 = np.loadtxt(folder/"path_inputs.csv",delimiter=",")
    t = np.linspace(0,2*np.pi,65)
    q1 = np.column_stack([50000+30000*np.sin(t),12000*np.cos(t)/.35,
                          9000*np.sin(t+.37)/.35])
    paths = {"P3_40":q3,"P1_40":q1,"P1_80":q1}
    scores = []
    for label,Q in paths.items():
        predictions = {key:f(Q) for key,f in models.items()}
        if label!="P1_80":
            archive = OUTPUT/"histories"
            archive.mkdir(exist_ok=True)
            prefix = label.split("_")[0]
            np.savetxt(archive/(prefix+"_inputs.csv"),Q,delimiter=",",fmt="%.17g")
            for key,values in predictions.items():
                np.savetxt(archive/(prefix+"_"+key+".csv"),values,delimiter=",",fmt="%.17g")
        if label=="P3_40":
            ref = np.loadtxt(folder/"reference_outputs.csv",delimiter=",")
            for key,archived in [("global_quadratic","quadratic"),("trilinear","trilinear")]:
                old = np.loadtxt(folder/(archived+"_predictions.csv"),delimiter=",")
                np.testing.assert_allclose(predictions[key],old,atol=1e-7,rtol=1e-10)
        else:
            mesh = label[-2:]
            ref = resultants(data/"Mechanical_Models/Raw/Enhanced_Reference"/("ray"+mesh+"_sections.csv"))
        for name,pred in predictions.items():
            assert ref.shape==pred.shape
            for kind in ["mean_force","fixed_point_stress"]:
                for periodic in (False,True):
                    sub = compare(label,name,kind,ref,pred,periodic)
                    scores.extend(sub)
                    if not periodic:
                        print(label,name,kind,"range",round(sub[0]["worst_range_error"],4),
                              "peak ratio",[round(float(r["peak_ratio"]),5) for r in sub],
                              "point",[int(r["pred_index"]) for r in sub],"regret",[round(float(r["location_regret"]),6) for r in sub])
    save("pooled_comparison.csv",scores)


if __name__=="__main__":
    main(Path(sys.argv[1]).resolve())
