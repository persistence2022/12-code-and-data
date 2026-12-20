
from pathlib import Path
import argparse,csv,json
from annular_model import build,branch,digest
from restart_checkpoints import add_checkpoints

def main():
 p=argparse.ArgumentParser(description=__doc__)
 p.add_argument('--job',required=True);p.add_argument('--folder',required=True)
 p.add_argument('--baseline-manifest');p.add_argument('--targets-csv');p.add_argument('--location',choices=['inner','outer'],default='inner')
 p.add_argument('--ray-layers',type=int,default=40);p.add_argument('--nside',type=int,default=12);p.add_argument('--nz',type=int,default=6)
 p.add_argument('--thickness-mm',type=float,default=35);p.add_argument('--preload-N',type=float,default=34000);p.add_argument('--preload-pattern',type=float,default=0)
 p.add_argument('--beam-scheme',choices=['original12','targeted24'],default='original12')
 p.add_argument('--formulation',choices=['reduced','enhanced','incompatible'],default='enhanced')
 a=p.parse_args();folder=Path(a.folder)
 if folder.exists() and any(folder.iterdir()):raise ValueError('Choose a new or empty output directory')
 if bool(a.baseline_manifest)!=bool(a.targets_csv):raise ValueError('A branch requires both a baseline manifest and target CSV')
 if a.baseline_manifest:
  base=json.loads(Path(a.baseline_manifest).read_text())
  with Path(a.targets_csv).open(newline='') as f:targets=[[float(r[k]) for k in ['N_N','Mx_Nmm','My_Nmm']] for r in csv.DictReader(f)]
  m=branch(a.job,folder,base,a.location,targets,increment=1.,initial_increment=1.,endpoints_only=True)
 else:
  if a.ray_layers%5:raise ValueError('Ray layers must be a positive multiple of five')
  m=build(a.job,folder,nside=a.nside,nz=a.nz,thickness=a.thickness_mm,preload=a.preload_N,preload_pattern=a.preload_pattern,ray_subdivisions=a.ray_layers//5,solid_type='C3D8I' if a.formulation=='incompatible' else 'C3D8R',beam_scheme=a.beam_scheme)
 inp=folder/(a.job+'.inp');text=inp.read_text()
 if not a.baseline_manifest and a.formulation=='enhanced':
  text=text.replace('*Solid Section, elset=SOLID_ALL, material=PLATE_ELASTIC','*Section Controls, name=ENHANCED_CONTROL, hourglass=ENHANCED\n*Solid Section, elset=SOLID_ALL, material=PLATE_ELASTIC, controls=ENHANCED_CONTROL')
 text=text.replace('*Element Output, elset=SOLID_ALL\nS, E','*Element Output, elset=SOLID_ALL\nMISESONLY')
 if a.baseline_manifest:text,indices=add_checkpoints(text,len(targets));m['restart_checkpoint_indices']=indices
 inp.write_text(text,encoding='ascii');m['input_sha256']=digest(inp)
 (folder/'input_manifest.json').write_text(json.dumps(m,indent=2),encoding='utf-8')
 print(json.dumps({'job':a.job,'input_sha256':m['input_sha256'],'finite_element_solves':0}))
if __name__=='__main__':main()
