from pathlib import Path
import csv
from itertools import product
import sys
import numpy as np
from P3_cycles import demand

out = Path(__file__).resolve().parent

def save(name, rows):
    with (out/name).open('w',newline='',encoding='utf-8-sig') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)

def ring_input(deg):
    t=np.linspace(0,8*np.pi,4097)
    return np.array([.8*np.sin(t),6*(np.cos(t)+.15*np.cos(2*t+.3)),
                     2*(np.sin(t+np.deg2rad(deg)+.4)+.15*np.sin(3*t+.7))])

def ring_control():
    ang=np.arange(8)*np.pi/4
    b=np.column_stack((np.ones(8),2*np.sin(ang),-2*np.cos(ang)))/8
    e=np.eye(8)-np.roll(np.eye(8),-1,axis=0)
    T=[]
    for c in (0,.2,.4,.6,.8,.95):
        for a in (range(0,180,15) if c else [0]):
            w=1+c*np.cos(2*(ang+np.pi/8-np.deg2rad(a)))
            k=2*np.eye(8)+e.T@np.diag(w)@e
            assert np.min(np.linalg.eigvalsh(k))>1.999999
            T.append(np.linalg.solve(k,b))
    T=np.concatenate(T)
    assert T.shape==(61*8,3) and np.max(abs(T[:,0]-1/16))<1e-13
    rows=[]
    for a in range(0,360,30):
        h=T@ring_input(a)
        u=h[:,:1024]
        z=np.take_along_axis(u,(np.arange(1025)+u.argmax(axis=1)[:,None])%1024,axis=1)
        for name,seq in [('reported',h),('periodic',z)]:
            peak=demand(seq,1.).reshape(61,8,2).max(axis=1)
            r=peak.max(axis=0)/peak.min(axis=0)
            rows.append(dict(case=name,phase_deg=a,ratio3=r[0],ratio5=r[1],
                        min_bolt=10+seq.min(),min_contact=10-seq.max()))
    save('ring_demand.csv',rows)
    for name in ('reported','periodic'):
        print(name, [max(r[k] for r in rows if r['case']==name) for k in ['ratio3','ratio5']])

def design(data):
    t=np.linspace(0,4*np.pi,129)
    q1=np.array([50+30*np.sin(t),12*np.cos(t)/.35,9*np.sin(t+.37)/.35])
    q2=np.array([50+20*np.sin(t+.3)+5*np.sin(2*t),(10*np.cos(t)+2*np.cos(3*t))/.35,11*np.sin(2*t+.47)/.35])
    q3=np.loadtxt(data/'Enhanced_Example/Data/Derived/Results/path_inputs.csv',delimiter=',').T/1000
    des=np.hstack([ring_input(a) for a in (0,120,240)])
    ev=np.hstack([ring_input(a) for a in range(0,360,30) if a%120])
    moment=lambda q:q@q.T/q.shape[1]
    print('Design/evaluation second moment max difference',abs(moment(des)-moment(ev)).max())
    rows=[]
    for name,q in [('ring_design_N',des),('ring_evaluation_N',ev),('P1_kN',q1),('P2_kN',q2),('P3_kN',q3)]:
        for objective,h in [('raw',q),('demeaned',q-q.mean(axis=1,keepdims=True))]:
            diag=np.diag(moment(h))
            choices=[x for x in product(range(1,5),repeat=3) if sum(x)==6]
            risk=lambda n:(diag/n).sum()
            best=min(choices,key=risk)
            b=risk((2,2,2))
            r=risk((1,4,1))
            rows.append(dict(target=name,objective=objective,rank=np.linalg.matrix_rank(h),W11=diag[0],W22=diag[1],W33=diag[2],
                risk222=b,risk141=r,delta141_pct=100*(r/b-1),best='n'+'-'.join(map(str,best)),best_change_pct=100*(risk(best)/b-1)))
            print(name,objective,np.linalg.matrix_rank(h),b,r,100*(r/b-1),best,100*(risk(best)/b-1))
    save('probe_design.csv',rows)

def paired(data):
    with (data/'Mathematical_Models/Data/Derived/Probe_Design/equal_energy_results.csv').open(encoding='utf-8-sig') as f:
        vals={}
        for row in csv.DictReader(f):
            if int(row['method_id'])!=2 or int(row['design_id']) not in (2,5) or int(row['path_index']) in (1,5,9):
                continue
            key=(float(row['noise_sd_N']),int(row['m']),int(row['model_id']),int(row['noise_replicate']),int(row['design_id']))
            vals.setdefault(key,[]).append(float(row['joint_pass']))
    assert all(len(v)==9 for v in vals.values())
    grid=lambda pos:sorted({k[pos] for k in vals})
    models,reps=grid(2),grid(3)
    assert len(models)==3 and len(reps)==100
    rows=[]
    for sigma,m in product(grid(0),grid(1)):
        a=100*np.array([[[np.mean(vals[sigma,m,i,j,d]) for j in reps] for i in models] for d in (2,5)])
        diff=a[1]-a[0]
        se=np.sqrt(diff.var(axis=1,ddof=1).sum()/900)
        rows.append(dict(noise_N=sigma,m=m,balanced_pct=a[0].mean(),weighted_pct=a[1].mean(),diff_pp=diff.mean(),
            mcse_pp=se,op1_pp=diff[0].mean(),op2_pp=diff[1].mean(),op3_pp=diff[2].mean()))
        if m==5: print(rows[-1])
    save('paired_estimates.csv',rows)

if __name__=='__main__':
    data=Path(sys.argv[1])
    ring_control()
    design(data)
    paired(data)
