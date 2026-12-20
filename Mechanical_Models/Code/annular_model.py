
from pathlib import Path
import argparse, json, hashlib, math
from datetime import datetime, timezone
import numpy as np

def digest(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()

def build(job, folder, nside=12, nz=6, thickness=35., preload=34000., preload_pattern=0., ray_subdivisions=2, solid_type="C3D8R", contact_method="default", beam_scheme="targeted24"):
    folder = Path(folder); folder.mkdir(parents=True, exist_ok=True)
    inp = folder/(job+".inp")
    if inp.exists():
        raise FileExistsError(str(inp))
    nb=8; R=350.; ri=280.; ro=420.; rh=11.; rw=20.
    nodes={}; sets={}; elements={}; elsets={}; lookup={}; mesh2={}; xylookup={}; quad2=[]
    def node(x,y,z,key):
        kk=(key,round(x,8),round(y,8),round(z,8))
        if kk not in lookup:
            lookup[kk]=len(nodes)+1; nodes[lookup[kk]]=(x,y,z)
        return lookup[kk]
    def xyid(x,y):
        kk=(round(x,8),round(y,8))
        if kk not in xylookup:
            xylookup[kk]=len(mesh2)+1; mesh2[xylookup[kk]]=(x,y)
        return xylookup[kk]
    for sector in range(nb):
        angle=sector*2*math.pi/nb
        rot=np.array([[math.cos(angle),-math.sin(angle)],[math.sin(angle),math.cos(angle)]])
        bd=[]
        for side in range(4):
            for j in range(nside):
                t=j/nside
                if side==0: r=ri+(ro-ri)*t; a=-math.pi/8
                elif side==1: r=ro; a=-math.pi/8+t*math.pi/4
                elif side==2: r=ro-(ro-ri)*t; a=math.pi/8
                else: r=ri; a=math.pi/8-t*math.pi/4
                bd.append(np.array([r*math.cos(a),r*math.sin(a)]))
        rings=[]
                                                                                
                                                                              
        for layer in range(5*ray_subdivisions+1):
            ring=[]
            for outer in bd:
                ray=outer-np.array([R,0.]); ray/=np.linalg.norm(ray)
                if layer<=ray_subdivisions:
                    radius=rh+(rw-rh)*layer/ray_subdivisions
                    p=np.array([R,0.])+radius*ray
                else:
                    fraction=(layer-ray_subdivisions)/(4*ray_subdivisions)
                    p=np.array([R,0.])+rw*ray+fraction*(outer-(np.array([R,0.])+rw*ray))
                ring.append(xyid(*rot.dot(p)))
            rings.append(ring)
        for layer in range(5*ray_subdivisions):
            for j in range(4*nside):
                jp=(j+1)%(4*nside)
                quad2.append([rings[layer][j],rings[layer+1][j],rings[layer+1][jp],rings[layer][jp]])
    dshape=np.array([[-1,-1,-1],[1,-1,-1],[1,1,-1],[-1,1,-1],
                     [-1,-1,1],[1,-1,1],[1,1,1],[-1,1,1]],float)/8
    contact_surfaces={}; determinants=[]; loading={}
    for body in ("LOWER","UPPER"):
        z0=-thickness if body=="LOWER" else 0.; node_map={}
        for iz in range(nz+1):
            for p,(x,y) in mesh2.items():
                node_map[iz,p]=node(x,y,z0+iz*thickness/nz,body)
        elsets[body+"_PLATE"]=[]; sur=[]
        for iz in range(nz):
            for q in quad2:
                conn=[node_map[iz,p] for p in q]+[node_map[iz+1,p] for p in q]
                det=float(np.linalg.det(np.array([nodes[n] for n in conn]).T.dot(dshape)))
                if det<=0: raise ValueError("Nonpositive Jacobian")
                determinants.append(det)
                e=len(elements)+1; elements[e]=(solid_type,conn); elsets[body+"_PLATE"].append(e)
                if (body=="LOWER" and iz==nz-1) or (body=="UPPER" and iz==0):
                    sur.append((e,"S2" if body=="LOWER" else "S1"))
        contact_surfaces[body]=sur
        for label,rad in (("INNER",ri),("OUTER",ro)):
            sets[body+"_"+label]=[n for (iz,p),n in node_map.items()
                                  if abs(math.hypot(*mesh2[p])-rad)<1e-6]
            if body=="UPPER":
                                                                            
                                                                                   
                weights={}
                chord=2*rad*math.sin(math.pi/(8*nside))
                for (iz,p),n in node_map.items():
                    if abs(math.hypot(*mesh2[p])-rad)<1e-6:
                        weights[n]=chord*thickness/nz*(.5 if iz in (0,nz) else 1.)
                ids=sorted(weights)
                basis=np.array([[1.,nodes[n][1],-nodes[n][0]] for n in ids])
                w=np.array([weights[n] for n in ids])
                                                       
                transfer=(w[:,None]*basis).dot(np.linalg.inv(basis.T.dot(w[:,None]*basis)))
                residual=basis.T.dot(transfer)-np.eye(3)
                loading[label.lower()]=dict(node_labels=ids,coordinates=[nodes[n] for n in ids],
                    area_weights_mm2=w.tolist(),unit_nodal_force_transfer=transfer.tolist(),
                    columns=["N_N","Mx_Nmm","My_Nmm"],dof=3,
                    resultant_max_abs_error=float(np.max(abs(residual))))
        for i in range(nb):
            bx=R*math.cos(i*2*math.pi/nb); by=R*math.sin(i*2*math.pi/nb)
            outside=nz if body=="UPPER" else 0
            sets[body+"_WASHER_"+str(i+1)]=[n for (iz,p),n in node_map.items()
                if iz==outside and math.hypot(mesh2[p][0]-bx,mesh2[p][1]-by)<=rw+1e-6]
    elsets["SOLID_ALL"]=elsets["LOWER_PLATE"]+elsets["UPPER_PLATE"]
    elsets["BOLT_ALL"]=[]; pretension_elements=[]
    half_length=thickness+10.
    original_z=np.linspace(-half_length,half_length,13)
    if beam_scheme=="targeted24":
                                                                            
                                                                           
                                                                     
        split=[3,2,2,2,2,1,1,2,2,2,2,3]
    elif beam_scheme=="original12":
        split=[1]*12
    else:
        raise ValueError(beam_scheme)
    bolt_z=[]
    parent_segment=[]
    for k,divisions in enumerate(split):
        bolt_z.extend(np.linspace(original_z[k],original_z[k+1],divisions+1)[:-1])
        parent_segment.extend([k]*divisions)
    bolt_z.append(original_z[-1])
    for i in range(nb):
        bx=R*math.cos(i*2*math.pi/nb); by=R*math.sin(i*2*math.pi/nb)
        bn=[node(bx,by,z,"BOLT_"+str(i)) for z in bolt_z]
        sets["BOLT_BOTTOM_"+str(i+1)]=[bn[0]]; sets["BOLT_TOP_"+str(i+1)]=[bn[-1]]
        elsets["BOLT_"+str(i+1)]=[]
        for k in range(len(bolt_z)-1):
            e=len(elements)+1; elements[e]=("B31",bn[k:k+2])
            elsets["BOLT_ALL"].append(e); elsets["BOLT_"+str(i+1)].append(e)
            if parent_segment[k]==5: pretension_elements.append(e)
        sets["PRETENSION_"+str(i+1)]=[node(0,0,0,"PRETENSION_"+str(i))]
    lines=["*Heading","Annular prestressed flexible annular connection; N mm MPa","*Node"]
    lines+=["%d, %.12g, %.12g, %.12g"%(n,*xyz) for n,xyz in nodes.items()]
    for typ in (solid_type,"B31"):
        lines.append("*Element, type="+typ)
        lines += [str(e)+", "+", ".join(str(n) for n in conn)
                  for e,(kind,conn) in elements.items() if kind==typ]
    for kind,mapping in (("Nset",sets),("Elset",elsets)):
        for name,ids in mapping.items():
            lines.append("*"+kind+", "+kind.lower()+"="+name)
            lines += [", ".join(map(str,ids[k:k+16])) for k in range(0,len(ids),16)]
    for body,surf in contact_surfaces.items():
        lines+=["*Surface, type=ELEMENT, name="+body+"_CONTACT"]+["%d, %s"%e for e in surf]
    lines+=["*Material, name=PLATE_ELASTIC","*Elastic","210000., 0.3",
        "*Material, name=BOLT_ELASTIC","*Elastic","206000., 0.3",
        "*Solid Section, elset=SOLID_ALL, material=PLATE_ELASTIC",",",
        "*Beam Section, elset=BOLT_ALL, material=BOLT_ELASTIC, section=CIRC","10.","1., 0., 0."]
    for i in range(nb):
        lines+=["*MPC","BEAM, UPPER_WASHER_%d, BOLT_TOP_%d"%(i+1,i+1),
            "BEAM, LOWER_WASHER_%d, BOLT_BOTTOM_%d"%(i+1,i+1),
            "*Pre-tension Section, element=%d, node=%d"%(pretension_elements[i],sets["PRETENSION_"+str(i+1)][0]),
            "0., 0., 1."]
    lines+=["*Surface Interaction, name=FRICTIONLESS","*Surface Behavior, pressure-overclosure=HARD"+(", DIRECT" if contact_method=="direct" else ""),
        "*Contact Pair, interaction=FRICTIONLESS, type=SURFACE TO SURFACE","UPPER_CONTACT, LOWER_CONTACT",
        "*Boundary","LOWER_INNER, 1, 3"]
    pretensions=[preload*(1+preload_pattern*math.cos(i*2*math.pi/nb)) for i in range(nb)]
    lines+=step("Seat",["PRETENSION_%d, 1, 20."%(i+1) for i in range(nb)],restart=False,endpoints_only=True)
    lines+=step("Pretension",["PRETENSION_%d, 1, %.12g"%(i+1,p) for i,p in enumerate(pretensions)],restart=False,endpoints_only=True)
    lines+=step("Lock",[],boundary=["*Boundary, fixed"]+
                ["PRETENSION_%d, 1, 1"%(i+1) for i in range(nb)],restart=True,endpoints_only=True)
    inp.write_text("\n".join(lines)+"\n",encoding="ascii")
    meta=dict(job=job,created_utc=datetime.now(timezone.utc).isoformat(),status="written",
        solid_type=solid_type,contact_method=contact_method,n_nodes=len(nodes),n_solid=len(elsets["SOLID_ALL"]),n_beam=len(elsets["BOLT_ALL"]),
        min_center_jacobian_mm3=min(determinants),geometry=dict(n_bolts=nb,bolt_radius_mm=R,
        inner_radius_mm=ri,outer_radius_mm=ro,thickness_mm=thickness,
        bolt_effective_length_mm=2*half_length,nside=nside,nz=nz,
        local_ray_subdivisions=ray_subdivisions,local_ray_layers=5*ray_subdivisions,
        beam_scheme=beam_scheme,beam_elements_per_bolt=len(bolt_z)-1,
        beam_initial_node_z_mm=[float(z) for z in bolt_z],
        original_target_z_mm=[float(z) for z in (original_z[:-1]+original_z[1:])/2],
        original_segment_subdivisions=split,
        unchanged_pretension_element_z_mm=[float(original_z[5]),float(original_z[6])]),
        preload_per_bolt_N=pretensions,preload_pattern=preload_pattern,
        input_sha256=digest(inp),loading=loading,baseline_step="Lock",baseline_step_number=3,
        units=dict(force="N",length="mm",stress="MPa",moment="N mm",energy="N mm"),
        boundary="Lower inner cylinder translations fixed; no loading RP or upper kinematic constraint.",
        material="Elastic plate E210000 MPa nu0.3; beam-bolt E206000 MPa nu0.3. Frictionless hard contact.",
        output_scope="Numerical flexible-connection model; no experiment and no tower-to-local-load mapping.")
    (folder/"input_manifest.json").write_text(json.dumps(meta,indent=2),encoding="utf-8")
    return meta

def step(name,loads,boundary=None,restart=False,increment=.1,initial_increment=None,endpoints_only=False):
    initial=min(.1,increment) if initial_increment is None else initial_increment
    out=["*Step, name="+name+", nlgeom=YES, inc=1000","*Static",
         "%.12g, 1., 1e-8, %.12g"%(initial,increment)]
    if boundary: out+=boundary
    out+=["*Cload, op=NEW"]+loads
    out+=["*Restart, write, "+("frequency=999999" if restart else "frequency=0"),
        "*Output, field, frequency="+("999999" if endpoints_only else "1"),"*Node Output","U, RF",
        "*Element Output, elset=SOLID_ALL","S, E",
        "*Element Output, elset=BOLT_ALL","SF, SM, S, E, NFORC, NFORCSO",
        "*Contact Output","CSTRESS, CDISP, CSTATUS, CFORCE",
        "*Output, history, frequency=1","*Energy Output",
        "ALLIE, ALLSE, ALLAE, ALLFD, ALLWK, ALLCCE, ALLCCDW, ALLCCSD, ETOTAL","*End Step"]
    return out

def branch(job,folder,baseline_meta,location,targets,increment=.25,initial_increment=None,endpoints_only=False):

    folder=Path(folder); folder.mkdir(parents=True,exist_ok=True); inp=folder/(job+".inp")
    if inp.exists(): raise FileExistsError(str(inp))
    loading=baseline_meta["loading"][location]
    matrix=np.array(loading["unit_nodal_force_transfer"]); ids=loading["node_labels"]
    lines=["*Heading","Independent branch from common locked pretension",
           "*Restart, read, step=3"]
    specs=[]
    for k,target in enumerate(targets,1):
        target=np.array(target,float); forces=matrix.dot(target)
        name="Load_%03d"%k
        lines+=step(name,["%d, 3, %.14g"%(n,f) for n,f in zip(ids,forces)],increment=increment,
                    initial_increment=(min(.1,increment) if k==1 else initial_increment),endpoints_only=endpoints_only)
        specs.append(dict(step=name,target_N_Mx_My=target.tolist(),nodal_forces_N=forces.tolist()))
    inp.write_text("\n".join(lines)+"\n",encoding="ascii")
    meta=dict(job=job,status="written",baseline_job=baseline_meta["job"],location=location,
              geometry=baseline_meta["geometry"],preload_per_bolt_N=baseline_meta["preload_per_bolt_N"],
              input_sha256=digest(inp),loading_node_labels=ids,steps=specs,increment=increment,
              initial_increment=initial_increment,endpoints_only=endpoints_only,
              restart=dict(step=3,increment="last",preload_state="same Lock for every branch"))
    (folder/"input_manifest.json").write_text(json.dumps(meta,indent=2),encoding="utf-8")
    return meta

