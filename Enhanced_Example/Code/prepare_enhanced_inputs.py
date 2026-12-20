from pathlib import Path
import argparse,csv,hashlib,json,math
import numpy as np

ROOT=Path(__file__).resolve().parent.parent

def read(path):
    return json.loads(Path(path).read_text(encoding='utf-8-sig'))

def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()

def rows(path):
    with Path(path).open(encoding='utf-8-sig',newline='') as f:
        return list(csv.DictReader(f))

def inputs(root=ROOT):
    root=Path(root)
    manifest=read(root/'Resources/input_manifest.json')
    bound={r['path']:r for r in manifest['files']}
    configuration='Resources/scientific_configuration.json'
    assert configuration in bound
    for rel,item in bound.items():
        assert not Path(rel).is_absolute() and '..' not in Path(rel).parts and ':' not in rel
        if rel.startswith('Data/Raw/') or rel==configuration:
            assert sha(root/rel)==item['sha256']
    config=read(root/configuration)
    geom=rows(root/'Data/Raw/section_coordinates.csv')
    assert len(geom)==96
    lookup={int(r['element']):r for r in geom}
    assert len(lookup)==96
    identity=[]
    for b in range(1,9):
        for j in range(1,13):
            matching=[r for r in geom if int(r['bolt'])==b and int(r['section'])==j]
            assert len(matching)==1
            r=matching[0]
            xyz=[float(r[k]) for k in ('x_mm','y_mm','z_mm')]
            expected=[350*math.cos((b-1)*math.pi/4),350*math.sin((b-1)*math.pi/4),-45+(j-.5)*7.5]
            assert np.allclose(xyz,expected,rtol=0,atol=1e-8)
            identity.append([b,j,*xyz])

    def response(name):
        c=config['acquisitions'][name]
        section_path=c['section_file'];frame_path=c['frame_file']
        assert section_path in bound and frame_path in bound
        section=rows(root/section_path);frames=rows(root/frame_path)
        assert section and frames and all(r['job']==c['identifier'] for r in section+frames)
        Q=[];Y=[]
        for step in c['steps']:
            s=[r for r in section if r['step']==step]
            endpoint=[r for r in c['endpoints'] if r['step']==step]
            assert len(endpoint)==1
            e=endpoint[0]
            assert int(e['frame'])>0 and np.isfinite(float(e['time']))
            f=[r for r in frames if r['step']==step and int(r['frame'])==int(e['frame']) and float(r['time'])==float(e['time'])]
            assert len(s)==96 and len(f)==1
            physical={}
            for r in s:
                g=lookup[int(r['element'])];key=(int(g['bolt']),int(g['section']))
                assert int(r['bolt'])==key[0] and key not in physical
                physical[key]=r
            C=np.array([[float(physical[(b,j)][k]) for k in ('SF1_N','SM1_Nmm','SM2_Nmm')] for b in range(1,9) for j in range(1,13)])
            assert np.isfinite(C).all()
            means=C[:,0].reshape(8,12).mean(axis=1)
            assert np.max(np.abs(means-[float(f[0][f'bolt_{b}_N']) for b in range(1,9)]))<1e-7
            abc=C/[math.pi*100,math.pi*250,math.pi*250]
            Y.append(means.tolist()+abc[:,0].tolist()+abc[:,1].tolist()+abc[:,2].tolist())
            Q.append([float(f[0][k])/d for k,d in zip(('N_N','Mx_Nmm','My_Nmm'),(1,350,350))])
        assert np.isfinite(Q).all() and np.isfinite(Y).all()
        return {'Q':Q,'Y':Y}

    train=response('training');path=response('primary_path');baseline=response('baseline')
    assert np.asarray(train['Q']).shape==(30,3) and np.asarray(train['Y']).shape==(30,296)
    assert np.array_equal(np.asarray(train['Q'])[:27],np.asarray(config['training_targets_N_equivalent']))
    assert len(np.unique(np.asarray(train['Q'])[:27],axis=0))==27
    assert np.array_equal(np.asarray(train['Q'])[27:],np.asarray(train['Q'])[[13,26,13]])
    assert len(path['Q'])==config['primary_path_endpoints']
    t=np.linspace(0,2*np.pi,len(path['Q']))
    expected=np.column_stack([1000*(50+25*np.sin(t+.61)+7*np.sin(3*t+.20)),1e6*(10*np.cos(t-.40)+3*np.sin(2*t+.70))/350,1e6*(8*np.sin(2*t+.90)+4*np.cos(3*t-.20))/350])
    assert np.max(np.abs(np.asarray(path['Q'])-expected))<1e-7
    assert len(baseline['Q'])==1 and np.max(np.abs(baseline['Q']))==0
    T=np.zeros((296,3))
    for k,name in enumerate(('axial','bending_x','bending_y')):
        plus=response(name+'_positive');minus=response(name+'_negative')
        q=np.zeros(3);q[k]=400
        assert np.allclose(plus['Q'],q[None,:],atol=1e-8,rtol=0)
        assert np.allclose(minus['Q'],-q[None,:],atol=1e-8,rtol=0)
        T[:,k]=(np.asarray(plus['Y'][0])-np.asarray(minus['Y'][0]))/800
    result={'dataset_role':'enhanced_connection_prescribed_path',
        'training':{'Q':train['Q'][:27],'Y':train['Y'][:27]},
        'excluded_repeats':{'Q':train['Q'][27:],'Y':train['Y'][27:]},
        'path':path,'local':{'T':T.tolist(),'Y0':baseline['Y'][0]},
        'section_identity':identity,'reference_radius_mm':350,'bolt_radius_mm':10,
        'preload_N':34000,'material_angles':128}
    if 'coarse_path' in config['acquisitions']:
        assert len(path['Q']) in (129,257)
        reference_count=(len(path['Q'])+1)//2
        coarse=response('coarse_path')
        assert np.asarray(coarse['Q']).shape==(reference_count,3) and np.asarray(coarse['Y']).shape==(reference_count,296)
        assert np.max(np.abs(np.asarray(coarse['Q'])-np.asarray(path['Q'])[::2]))<1e-7
        result['sampling_reference']=coarse
    if 'earlier_path' in config['acquisitions']:
        assert len(path['Q'])==257
        earlier=response('earlier_path')
        assert np.asarray(earlier['Q']).shape==(65,3) and np.asarray(earlier['Y']).shape==(65,296)
        assert np.max(np.abs(np.asarray(earlier['Q'])-np.asarray(path['Q'])[::4]))<1e-7
        result['earlier_reference']=earlier
    return result

def prepare(output,root=ROOT):
    output=Path(output)
    assert not output.exists(),'Choose a new output file.'
    result=inputs(root)
    output.parent.mkdir(parents=True,exist_ok=True)
    output.write_text(json.dumps(result,ensure_ascii=False,separators=(',',':'))+'\n',encoding='utf-8')
    print(json.dumps({'output':str(output),'training_states':27,'excluded_repeats':3,'path_endpoints':len(result['path']['Q']),'output_channels':296}))
    return output

if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('output');args=parser.parse_args();prepare(args.output)
