from pathlib import Path
import sys
import csv
import numpy as np
from P3_cycles import demand,histories,readcsv
from ring_design import save

def resultants(f):
    rows=readcsv(f)
    z=np.array([[int(r['step'].split('_')[-1]),int(r['bolt']),int(r['element']),
          float(r['SF1_N']),float(r['SM1_Nmm']),float(r['SM2_Nmm'])] for r in rows])
    z=z[np.lexsort((z[:,2],z[:,1],z[:,0]))].reshape(-1,96,6)
    assert np.all(z[:,:,1]==np.repeat(np.arange(1,9),12))
    assert np.all(z[:,:,0]==np.arange(1,len(z)+1)[:,None])
    assert np.all(z[:,:,2]==z[0,:,2])
    force=z[:,:,3]
    return np.column_stack([force.reshape(-1,8,12).mean(2),force/(100*np.pi),
                            z[:,:,4]/(250*np.pi),z[:,:,5]/(250*np.pi)])

def main(data):
    root=data/'Enhanced_Example/Data'
    load=lambda name:np.loadtxt(root/'Derived/Results'/(name+'.csv'),delimiter=',')
    y=resultants(root/'Raw/Primary_Path/section_resultants.csv')
    np.testing.assert_allclose(y,load('reference_outputs'),rtol=1e-10,atol=1e-10)
    print('P3 raw to saved maximum absolute difference by channel type',
          abs(y[:,:8]-load('reference_outputs')[:,:8]).max(),abs(y[:,8:]-load('reference_outputs')[:,8:]).max())
    q=load('path_inputs').T
    geo=readcsv(data/'Mechanical_Models/Raw/Geometry/enhanced_ray40_beams.csv')
    xy=np.array([(float(r['x0_mm']),float(r['y0_mm'])) for r in geo if int(r['section_index'])==1])
    assert np.allclose(xy/350,np.c_[np.cos(np.arange(8)*np.pi/4),np.sin(np.arange(8)*np.pi/4)])

    g=np.c_[np.ones(8),2*xy[:,1]/350,-2*xy[:,0]/350]/8
    ranks=[]
    for name,x in [('external_load_only',g@q),('FE_mean_force',y[:,:8].T)]:
        d=demand(x,34000.)
        for j,m in enumerate([3,5]):
            print(name,m,d[:,j].argmax()+1)
            for b,val in enumerate(d[:,j]):
                ranks.append(dict(signal=name,m=m,bolt=b+1,demand=val,normalized_to_own_peak=val/d[:,j].max()))
    save('P3_ranking.csv',ranks)
    field=[]
    for kind in ['mean_force','fixed_point_stress']:
        h,scale=histories(y,kind)
        D=demand(h,scale)[:,1]
        r=np.ptp(h,axis=1)
        for mtd in ['local_full','two_gain','affine','quadratic','trilinear','gp']:
            if kind!='mean_force' and mtd=='two_gain': continue
            p=np.ptp(histories(load(mtd+'_predictions'),kind)[0],axis=1)
            err=abs(r-p)/np.maximum(r,scale/340)
            for tag,i in [('highest_D5',D.argmax()),('worst_relative_range',err.argmax())]:
                field.append(dict(functional=kind,method=mtd,location=tag,idx=i+1,
                       ref_range=r[i],pred_range=p[i],rel_error_pct=err[i]*100,
                       local_fraction_of_peak_D5=D[i]/D.max(),error_median_pct=np.median(err)*100,
                       error_p95_pct=np.percentile(err,95)*100))
    save('P3_range.csv',field)
    baseline=[]
    for f in sorted((data/'Mathematical_Models/Data/Raw/Default_Connection').glob('sections_P*.csv')):
        z=resultants(f)
        h,scale=histories(z,'fixed_point_stress')
        ax=z[:,8:104].T
        d=demand(h,scale)
        a=demand(ax,scale)
        i=d[:,1].argmax()
        row=dict(path=f.stem,range_amplification=np.ptp(h,axis=1).max()/np.ptp(ax,axis=1).max(),
                 D3_ratio=d[:,0].max()/a[:,0].max(),D5_ratio=d[:,1].max()/a[:,1].max(),
                 D5_bolt=i//1536+1,D5_section=i//128%12+1,D5_angle_deg=i%128*360/128)
        print(row)
        baseline.append(row)
    assert len(baseline)==4
    save('default_stress.csv',baseline)
    for r in readcsv(data/'Mechanical_Models/Derived/Computed/Beam_Sampling/connection_sampling_comparison.csv'):
        v=100*abs(float(r['beam12'])/float(r['beam24'])-1)
        assert abs(v-float(r['relative_change_percent']))<1e-8
        if r['quantity']=='fiber_D5':print(r['location'],r['sampling_domain'],v)

if __name__=='__main__':
    main(Path(sys.argv[1]))
