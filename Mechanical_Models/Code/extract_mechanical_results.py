


from odbAccess import openOdb
from pathlib import Path
import argparse, json, csv, math, hashlib, time
import numpy as np

def sha(p):
    h=hashlib.sha256()
    with Path(p).open("rb") as f:
        for chunk in iter(lambda:f.read(8*1024*1024),b""): h.update(chunk)
    return h.hexdigest()

def write_csv(path,rows):
    if not rows: return
    keys=list(rows[0])
    for r in rows:
        for k in r:
            if k not in keys: keys.append(k)
    with Path(path).open("w",newline="",encoding="utf-8") as f:
        w=csv.DictWriter(f,fieldnames=keys); w.writeheader(); w.writerows(rows)

def value_data(v):

    return v.dataDouble if str(v.precision)=="DOUBLE_PRECISION" else v.data

def sf_values(fr,ins):
    out={}
    for i in range(1,9):
        data=[float(value_data(v)[0]) for v in fr.fieldOutputs["SF"].getSubset(region=ins.elementSets["BOLT_"+str(i)]).values]
        out["bolt_%d_N"%i]=sum(data)/len(data)
        out["bolt_%d_range_N"%i]=max(data)-min(data)
    return out

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("--native-root",required=True); ap.add_argument("--job",required=True)
    ap.add_argument("--output",required=True)
    ap.add_argument("--endpoint-only",action="store_true",
        help="Process final frame of each step; independent restart reset still checked from first frame SF.")
    ap.add_argument("--field-tables",choices=["all","first-last","none"],default="all",
        help="Spatial displacement/contact CSV sampling; complete ODB remains authoritative.")
    ap.add_argument("--load-count",type=int,default=0,help="Explicit complete Load_001..N prefix only.")
    a=ap.parse_args()
    start=time.perf_counter(); native=Path(a.native_root); folder=native/a.job
    out=Path(a.output); out.mkdir(parents=True,exist_ok=True)
    meta=json.loads((folder/"input_manifest.json").read_text(encoding="utf-8"))
    odbpath=folder/(a.job+".odb"); before=sha(odbpath)
    odb=openOdb(str(odbpath),readOnly=True); ins=odb.rootAssembly.instances["PART-1-1"]
    coords={n.label:np.array(n.coordinates,dtype=float) for n in ins.nodes}
    pretension_node_labels={ns.nodes[0].label for name,ns in ins.nodeSets.items() if name.startswith("PRETENSION_")}
    weights={}; volumes={}; interior={}
    ds=np.array([[-1,-1,-1],[1,-1,-1],[1,1,-1],[-1,1,-1],
                 [-1,-1,1],[1,-1,1],[1,1,1],[-1,1,1]],float)/8
    tplate=meta["geometry"]["thickness_mm"]
    for e in ins.elementSets["SOLID_ALL"].elements:
        xyz=np.array([coords[n] for n in e.connectivity])
        volumes[e.label]=abs(float(np.linalg.det(xyz.T.dot(ds)))*8)
        c=xyz.mean(axis=0); r=math.hypot(c[0],c[1])
                                                                                              
        near_bolt=min(math.hypot(c[0]-350*math.cos(i*math.pi/4),c[1]-350*math.sin(i*math.pi/4)) for i in range(8))
        interior[e.label]=(290<r<410 and near_bolt>25 and abs(c[2])<tplate-3)
    for e in ins.elementSets["UPPER_PLATE"].elements:
        face=[n for n in e.connectivity if abs(coords[n][2])<1e-8]
        if len(face)!=4: continue
        xy=np.array([coords[n][:2] for n in face]); center=xy.mean(axis=0)
        face.sort(key=lambda n:math.atan2(coords[n][1]-center[1],coords[n][0]-center[0]))
        area=abs(sum(coords[face[j]][0]*coords[face[(j+1)%4]][1]-
            coords[face[(j+1)%4]][0]*coords[face[j]][1] for j in range(4)))/2
        for n in face: weights[n]=weights.get(n,0.)+area/4
    A=sum(weights.values()); V=sum(volumes.values())
    if "baseline_job" in meta:
        base=meta["baseline_job"]; baseodb=openOdb(str(native/base/(base+".odb")),readOnly=True)
        baseins=baseodb.rootAssembly.instances["PART-1-1"]
        lock=baseodb.steps["Lock"].frames[-1]
        basesf=sf_values(lock,baseins)
        basecp={v.nodeLabel:float(value_data(v)) for v in lock.fieldOutputs["CPRESS"].values if v.nodeLabel in weights}
        baseu={v.nodeLabel:np.array(value_data(v),dtype=float) for v in lock.fieldOutputs["U"].values}
        baseodb.close()
    else:
        lock=odb.steps["Lock"].frames[-1]; basesf=sf_values(lock,ins)
        basecp={v.nodeLabel:float(value_data(v)) for v in lock.fieldOutputs["CPRESS"].values if v.nodeLabel in weights}
        baseu={v.nodeLabel:np.array(value_data(v),dtype=float) for v in lock.fieldOutputs["U"].values}
    baseactive={n:basecp.get(n,0.)>1e-4 for n in weights}
    specs={s["step"]:s for s in meta.get("steps",[])}
    previous=np.zeros(3); previousnodal=np.zeros(len(meta.get("loading_node_labels",[])))
    rows=[]; energies=[]; fields={}; field_precision={}
    bolt_of_element={e.label:i for i in range(1,9) for e in ins.elementSets["BOLT_"+str(i)].elements}
    beam_connectivity={e.label:list(e.connectivity) for e in ins.elementSets["BOLT_ALL"].elements}
    endpoint_force_count=0
    ef=(out/"endpoint_bolt_endforces.csv").open("w",newline="",encoding="utf-8")
    ew=csv.DictWriter(ef,fieldnames=["job","step","bolt","element","end","node",
        "x0_mm","y0_mm","z0_mm","U1_mm","U2_mm","U3_mm"]+
        ["NFORC%d"%i for i in range(1,7)]+["NFORCSO%d"%i for i in range(1,7)])
    ew.writeheader()
    nf=(out/"endpoint_displacements.csv").open("w",newline="",encoding="utf-8")
    cf=(out/"endpoint_contact.csv").open("w",newline="",encoding="utf-8")
    bf=(out/"endpoint_bolt_sections.csv").open("w",newline="",encoding="utf-8")
    nw=csv.DictWriter(nf,fieldnames=["job","step","node","x_mm","y_mm","z_mm","U1_mm","U2_mm","U3_mm","dU1_mm","dU2_mm","dU3_mm"])
    cw=csv.DictWriter(cf,fieldnames=["job","step","node","x_mm","y_mm","weight_mm2","CPRESS_MPa","COPEN_mm",
        "CNORMF1_N","CNORMF2_N","CNORMF3_N","CSTATUS","active","baseline_active"])
    bw=csv.DictWriter(bf,fieldnames=["job","step","bolt","element","SF1_N","SF2_N","SF3_N",
        "SM1_Nmm","SM2_Nmm","SM3_Nmm","max_section_mises_MPa"])
    nw.writeheader();cw.writeheader();bw.writeheader()
    selected_steps=[(sn,st) for sn,st in odb.steps.items() if not a.load_count or (sn.startswith("Load_") and int(sn[5:])<=a.load_count)]
    if a.load_count:
        assert [sn for sn,st in selected_steps]==["Load_%03d"%k for k in range(1,a.load_count+1)]
        assert all(abs(st.frames[-1].frameValue-st.timePeriod)<1e-10 for sn,st in selected_steps)
    for sn,st in selected_steps:
        fields[sn]=list(st.frames[-1].fieldOutputs.keys())
        field_precision[sn]=str(st.frames[-1].fieldOutputs["SF"].values[0].precision)
        hist={}
        for reg in st.historyRegions.values():
            for k,h in reg.historyOutputs.items():
                if k.startswith("ALL") or k=="ETOTAL": hist[k]=h.data
        for tm,_ in hist.get("ALLWK",[]):
            r=dict(job=a.job,step=sn,time=float(tm))
            for k,data in hist.items(): r[k]=float(min(data,key=lambda x:abs(x[0]-tm))[1])
            r["identity_residual_Nmm"]=r.get("ETOTAL",0)-(r.get("ALLIE",0)+r.get("ALLFD",0)+
                r.get("ALLCCE",0)+r.get("ALLCCSD",0)-r.get("ALLWK",0)-r.get("ALLCCDW",0))
            energies.append(r)
        target=np.array(specs[sn]["target_N_Mx_My"]) if sn in specs else np.zeros(3)
        targetnodal=np.array(specs[sn]["nodal_forces_N"]) if sn in specs else np.zeros(len(previousnodal))
        for fi,fr in enumerate(st.frames):
            if a.endpoint_only and fi!=len(st.frames)-1: continue
            tm=float(fr.frameValue); frac=tm/st.timePeriod
            q=previous+(target-previous)*frac
            fn=previousnodal+(targetnodal-previousnodal)*frac
            u={v.nodeLabel:np.array(value_data(v),dtype=float) for v in fr.fieldOutputs["U"].values}
            rf=fr.fieldOutputs["RF"].getSubset(region=ins.nodeSets["LOWER_INNER"]).values
            reaction=sum((np.array(value_data(v),dtype=float) for v in rf),np.zeros(3))
            rm=sum((np.cross(coords[v.nodeLabel]+u[v.nodeLabel],np.array(value_data(v),dtype=float)) for v in rf),np.zeros(3))
            applied=np.array([0.,0.,sum(fn)])
            am=sum((np.cross(coords[n]+u[n],np.array([0.,0.,f])) for n,f in
                    zip(meta.get("loading_node_labels",[]),fn)),np.zeros(3))
            r=dict(job=a.job,step=sn,frame=fi,time=tm,location=meta.get("location","baseline"),
                   N_N=float(q[0]),Mx_Nmm=float(q[1]),My_Nmm=float(q[2]))
            for i,ax in enumerate("xyz"):
                r["reaction_"+ax+"_N"]=float(reaction[i])
                r["reaction_M"+ax+"_Nmm"]=float(rm[i])
                r["applied_current_M"+ax+"_Nmm"]=float(am[i])
                r["balance_"+ax+"_N"]=float(reaction[i]+applied[i])
                r["balance_M"+ax+"_Nmm"]=float(rm[i]+am[i])
            r.update(sf_values(fr,ins))
            section_forces={v.elementLabel:np.array(value_data(v),dtype=float) for v in
                            fr.fieldOutputs["SF"].getSubset(region=ins.elementSets["BOLT_ALL"]).values}
            section_moments={v.elementLabel:np.array(value_data(v),dtype=float) for v in
                            fr.fieldOutputs["SM"].getSubset(region=ins.elementSets["BOLT_ALL"]).values}
            beam_stress={}
            for v in fr.fieldOutputs["S"].getSubset(region=ins.elementSets["BOLT_ALL"]).values:
                beam_stress[v.elementLabel]=max(beam_stress.get(v.elementLabel,0.),float(v.mises))
            for i in range(1,9):
                ids=[e for e,b in bolt_of_element.items() if b==i]
                r["bolt_%d_max_torsion_Nmm"%i]=max(abs(section_moments[e][2]) for e in ids)
                r["bolt_%d_max_bending_Nmm"%i]=max(float(np.linalg.norm(section_moments[e][0:2])) for e in ids)
                r["bolt_%d_max_transverse_N"%i]=max(float(np.linalg.norm(section_forces[e][1:3])) for e in ids)
                r["bolt_%d_max_section_mises_MPa"%i]=max(beam_stress[e] for e in ids)
            for i in range(1,9): r["delta_bolt_%d_N"%i]=r["bolt_%d_N"%i]-basesf["bolt_%d_N"%i]
            cp={v.nodeLabel:float(value_data(v)) for v in fr.fieldOutputs["CPRESS"].values if v.nodeLabel in weights}
            ckeys={prefix:next((key for key in fr.fieldOutputs.keys() if key.split()[0]==prefix),None)
                   for prefix in ("COPEN","CNORMF","CSTATUS")}
            cop={v.nodeLabel:float(value_data(v)) for v in fr.fieldOutputs[ckeys["COPEN"]].values} if ckeys["COPEN"] else {}
            cnf={v.nodeLabel:np.array(value_data(v),dtype=float) for v in fr.fieldOutputs[ckeys["CNORMF"]].values} if ckeys["CNORMF"] else {}
            cst={v.nodeLabel:float(value_data(v)) for v in fr.fieldOutputs[ckeys["CSTATUS"]].values} if ckeys["CSTATUS"] else {}
            contact_force=sum((cnf[n] for n in weights if n in cnf),np.zeros(3))
            for ia,ax in enumerate("xyz"):r["upper_contact_force_"+ax+"_N"]=float(contact_force[ia])
            area_active=sum(weights[n] for n in weights if cp.get(n,0.)>1e-4)
            r["positive_pressure_area_fraction"]=area_active/A
            r["changed_active_area_fraction"]=sum(weights[n] for n in weights if
                (cp.get(n,0.)>1e-4)!=baseactive[n])/A
            pressureforce=sum(weights[n]*cp.get(n,0.) for n in weights)
            r["pressure_quadrature_force_N"]=pressureforce
            r["pressure_centroid_radius_mm"]=sum(weights[n]*cp.get(n,0.)*math.hypot(*coords[n][:2])
                for n in weights)/max(pressureforce,1e-30)
            r["max_CPRESS_MPa"]=max(cp.values()) if cp else 0.
            r["max_COPEN_mm"]=max(cop.get(n,0.) for n in weights)
            r["min_COPEN_mm"]=min(cop.get(n,0.) for n in weights)
            compact="MISESONLY" in fr.fieldOutputs.keys()
            bulk=fr.fieldOutputs["MISESONLY" if compact else "S"].getSubset(region=ins.elementSets["SOLID_ALL"]).bulkDataBlocks
            slabels=np.concatenate([np.asarray(b.elementLabels,dtype=int) for b in bulk])
            smises=np.concatenate([np.asarray(b.data if compact else b.mises,dtype=float).reshape(-1) for b in bulk])
            r["max_solid_mises_MPa"]=float(smises.max())
            r["max_interior_solid_mises_MPa"]=float(smises[np.asarray([interior[int(e)] for e in slabels])].max())
            if np.any(smises>345):
                unique,counts=np.unique(slabels,return_counts=True)
                gpweight={int(e):volumes[int(e)]/int(c) for e,c in zip(unique,counts)}
                r["volume_above345_fraction"]=sum(gpweight[int(e)] for e in slabels[smises>345])/V
            else:r["volume_above345_fraction"]=0.
            r["max_beam_section_mises_MPa"]=max(v.mises for v in fr.fieldOutputs["S"].getSubset(region=ins.elementSets["BOLT_ALL"]).values)
            r["max_U_magnitude_mm"]=max(float(np.linalg.norm(v)) for n,v in u.items()
                if n not in pretension_node_labels)
            rows.append(r)
            if fi==len(st.frames)-1:
                endfields={}
                for prefix in ("NFORC","NFORCSO"):
                    for component in range(1,7):
                        key=prefix+str(component)
                        if key not in fr.fieldOutputs:
                            raise RuntimeError("Version8 requires actual end-force output: "+sn+" "+key)
                        endfields[key]={(v.elementLabel,v.nodeLabel):float(value_data(v)) for v in
                            fr.fieldOutputs[key].getSubset(region=ins.elementSets["BOLT_ALL"]).values}
                for e,connection in beam_connectivity.items():
                    for end,n in enumerate(connection,1):
                        xyz=coords[n];dis=u[n]
                        er=dict(job=a.job,step=sn,bolt=bolt_of_element[e],element=e,end=end,node=n,
                            x0_mm=xyz[0],y0_mm=xyz[1],z0_mm=xyz[2],
                            U1_mm=dis[0],U2_mm=dis[1],U3_mm=dis[2])
                        er.update({key:values[(e,n)] for key,values in endfields.items()})
                        ew.writerow(er);endpoint_force_count+=1
                for e,bolt in bolt_of_element.items():
                    fs=section_forces[e];ms=section_moments[e]
                    bw.writerow(dict(job=a.job,step=sn,bolt=bolt,element=e,
                        SF1_N=fs[0],SF2_N=fs[1],SF3_N=fs[2],SM1_Nmm=ms[0],SM2_Nmm=ms[1],SM3_Nmm=ms[2],
                        max_section_mises_MPa=beam_stress[e]))
                write_spatial=(a.field_tables=="all" or
                    (a.field_tables=="first-last" and sn in (list(odb.steps.keys())[0],list(odb.steps.keys())[-1])))
                for n,dis in (u.items() if write_spatial else []):
                    xyz=coords[n]; d=dis-baseu.get(n,np.zeros(3))
                    nw.writerow(dict(job=a.job,step=sn,node=n,x_mm=xyz[0],y_mm=xyz[1],z_mm=xyz[2],
                        U1_mm=dis[0],U2_mm=dis[1],U3_mm=dis[2],dU1_mm=d[0],dU2_mm=d[1],dU3_mm=d[2]))
                for n,w in (weights.items() if write_spatial else []):
                    nforce=cnf.get(n,np.zeros(3))
                    cw.writerow(dict(job=a.job,step=sn,node=n,x_mm=coords[n][0],y_mm=coords[n][1],
                        weight_mm2=w,CPRESS_MPa=cp.get(n,0.),COPEN_mm=cop.get(n,0.),
                        CNORMF1_N=nforce[0],CNORMF2_N=nforce[1],CNORMF3_N=nforce[2],CSTATUS=cst.get(n,0.),
                        active=int(cp.get(n,0.)>1e-4),baseline_active=int(baseactive[n])))
        previous=target; previousnodal=targetnodal
    reset_sf=sf_values(odb.steps[list(odb.steps.keys())[0]].frames[0],ins)
    restart_reset=max(abs(reset_sf["bolt_%d_N"%i]-basesf["bolt_%d_N"%i]) for i in range(1,9)) if "baseline_job" in meta else None
    odb.close();nf.close();cf.close();bf.close();ef.close(); after=sha(odbpath)
    write_csv(out/"frame_results.csv",rows)
    write_csv(out/"energy_history.csv",energies)
    endpoints=[r for i,r in enumerate(rows) if i==len(rows)-1 or rows[i+1]["step"]!=r["step"]]
    summary=dict(job=a.job,status="extracted_read_only",odb_path=str(odbpath),output_schema="annular_native_results",
        endpoint_endforce_records=endpoint_force_count,
        beam_elements_per_bolt={str(i):sum(b==i for b in bolt_of_element.values()) for i in range(1,9)},
        endforce_convention="NFORCSO1/4/5 provide same-positive-section axial/bending force at both ends in the element section frame. NFORC1..6 are global nodal internal-force components, requiring first/second-node signs for section comparison. No shear/torsion interpolation is qualified.",
        processed_frames="step endpoints only" if a.endpoint_only else "all available frames",
        spatial_field_tables=a.field_tables,
        bulk_mises_note="Use compact MISESONLY scalar values when present, otherwise S bulk invariants. MISESONLY was observed as DOUBLE_PRECISION in the actual output-only replay. Threshold volumes use equal integration-point fraction of initial element volume, not deformed quadrature.",

        extractor_sha256=sha(__file__),
        odb_sha256_before=before,odb_sha256_after=after,odb_unchanged=before==after,
        input_sha256=sha(folder/(a.job+".inp")),elapsed_seconds=time.perf_counter()-start,
        contact_threshold_MPa=1e-4,contact_initial_area_mm2=A,solid_initial_volume_mm3=V,
        contact_area_method="Initial upper interface quadrilateral polygon area lumped 1/4 to nodes.",
        pressure_force_method="Area-lumped nodal pressure quadrature, not the exact assembled contact force.",
        interior_definition="Element centroid 290<r<410 mm; distance to every bolt axis >25 mm; |z|<plate thickness-3 mm.",
        force_method="SF1 positive tension; arithmetic mean of actual B31 IP values per bolt in this raw table. This equals the frozen mean only on original12 meshes. A targeted24 diagnostic must reconstruct the original12 material coordinates and retain equal1/12 weights; its raw24 mean is not a replacement training target.",
        moment_method="Nodal external forces and lower-inner reactions with deformed-coordinate moment arms.",
        baseline_bolt_forces_N=[basesf["bolt_%d_N"%i] for i in range(1,9)],
        baseline_restart_max_reset_N=restart_reset,
        endpoints=endpoints,field_keys=fields,section_force_field_precision=field_precision)
    summary["selected_load_prefix_count"]=a.load_count
    summary["whole_job_success_inferred_from_prefix"]=False
    (out/"summary.json").write_text(json.dumps(summary,indent=2),encoding="utf-8")
    print(json.dumps({k:v for k,v in summary.items() if k not in ("endpoints","field_keys")}))

if __name__=="__main__": main()
