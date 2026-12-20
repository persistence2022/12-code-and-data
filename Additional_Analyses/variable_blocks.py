from pathlib import Path
import numpy as np
from P3_cycles import demand
from ring_design import save

def transfer(c):
    t=np.arange(8)*np.pi/4
    w=1+c*np.cos(2*(t+np.pi/8-np.pi/4))
    e=np.eye(8)-np.roll(np.eye(8),-1,axis=0)
    b=np.stack((np.ones(8),2*np.sin(t),-2*np.cos(t)),axis=1)/8
    return np.linalg.solve(2*np.eye(8)+e.T@np.diag(w)@e,b)

def block(phases,n):
    k=np.arange(1,21)
    a=1/np.sqrt(k)
    u=np.cos(phases[:,:,None]+2*np.pi*k[None,:,None]*np.arange(n)/n)
    return np.array([.6,3.,2.])[:,None]*np.einsum('j,ijk->ik',a,u)/np.sqrt(a@a/2)

def close(h,periodic):
    n=h.shape[1]
    if periodic:
        return np.take_along_axis(h,(np.arange(n+1)+h.argmax(axis=1)[:,None])%n,axis=1)
    return np.column_stack((h,h[:,0]))

def run():
    ref,model=transfer(.95),transfer(0)
    assert np.allclose(ref[:,0],model[:,0])
    rows=[]
    rng=np.random.Generator(np.random.PCG64(20261219))
    phases=rng.uniform(0,2*np.pi,(12,3,20))
    np.savetxt(Path(__file__).with_name('block_phases.csv'),phases.reshape(36,20),delimiter=',',fmt='%.17g')
    for i,phi in enumerate(phases,1):
        for n in [2048,4096]:
            q=block(phi,n)
            r,p=ref@q,model@q
            reserve=10-max(abs(r).max(),abs(p).max())
            assert reserve>0
            alpha=(np.ptp(r,axis=1)/np.ptp(p,axis=1))[:,None]
            for cyl in [False,True]:
                d=demand(close(r,cyl),1.)
                e=demand(close(p,cyl),1.)
                adjusted=demand(close(alpha*p,cyl),1.)
                np.testing.assert_allclose(adjusted,e*alpha**[3,5],rtol=1e-10)
                for j,m in enumerate((3,5)):
                    rows.append(dict(block=i,intervals=n,window='periodic' if cyl else 'finite',
                          m=m,reserve_N=reserve,ref_peak=d[:,j].max(),ref_bolt=d[:,j].argmax()+1,
                          pred_bolt=e[:,j].argmax()+1,raw_ratio=e[:,j].max()/d[:,j].max(),
                          matched_ratio=adjusted[:,j].max()/d[:,j].max()))
    save('variable_blocks.csv',rows)
    print('Reserve',min(row['reserve_N'] for row in rows))
    for cyl in ('finite','periodic'):
        for m in (3,5):
            a=[r for r in rows if r['m']==m and r['window']==cyl]
            hi=a[1::2]
            print(cyl,m,'bolts',sorted(set(int(r['ref_bolt']) for r in hi)))
            for k in ['raw_ratio','matched_ratio','ref_peak']:
                v=np.array([r[k]for r in hi])
                print(k,'min,max,nlow,nhigh,refinement',v.min(),v.max(),(v<.9).sum(),(v>1.1).sum(),max(abs(np.array([r[k]for r in a[::2]])/v-1)))
if __name__=='__main__':
    run()
