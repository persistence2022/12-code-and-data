





from pathlib import Path
import argparse,hashlib,json,re,shutil,subprocess,sys,time
from datetime import datetime,timezone

def sha(path):
    h=hashlib.sha256()
    with Path(path).open('rb') as f:
        for block in iter(lambda:f.read(8*1024*1024),b''):h.update(block)
    return h.hexdigest()

def prepare(runs,work,abaqus,jobs,cpus,memory):
    runs=Path(runs).resolve();work=Path(work).resolve()
    if not runs.is_dir():raise ValueError('Missing delivered run archive')
    str(work).encode('ascii')
    if work.is_relative_to(runs) or runs.is_relative_to(work):raise ValueError('Work and archive trees overlap')
    if cpus<1 or memory<512:raise ValueError('Invalid CPU or memory request')
    available={}
    for path in runs.glob('*/input_manifest.json'):
        meta=json.loads(path.read_text());job=meta['job']
        if job in available:raise ValueError('Duplicate job identity')
        available[job]=(path.parent,meta)
    ordered=[];seen=set();pending=set()
    def add(job):
        if job in seen:return
        if job in pending:raise ValueError('Cyclic restart dependency')
        if not re.fullmatch('[A-Za-z][A-Za-z0-9_]*',job) or job not in available:raise ValueError('Missing or invalid job '+job)
        pending.add(job)
        baseline=available[job][1].get('baseline_job')
        if baseline:add(baseline)
        pending.remove(job);seen.add(job);ordered.append(job)
    for job in jobs:add(job)
    if not ordered:raise ValueError('Explicit jobs are required')
    plan=[]
    for job in ordered:
        folder,meta=available[job];inp=folder/(job+'.inp')
        if sha(inp)!=meta['input_sha256']:raise ValueError('Input identity mismatch '+job)
        text=inp.read_text()
        if '*include' in text.lower():raise ValueError('Unpackaged include '+job)
        target=work/job
        if target.exists() and (not target.is_dir() or any(target.iterdir())):raise ValueError('Replay directory is not empty '+str(target))
        cmd=[str(abaqus),'job='+job,'input='+job+'.inp','cpus='+str(cpus),'memory='+str(memory)+'mb','output_precision=full','interactive']
        baseline=meta.get('baseline_job')
        if baseline:cmd.insert(3,'oldjob='+str(work/baseline/baseline))
        plan.append(dict(job=job,source=str(inp),input_sha256=sha(inp),manifest=str(folder/'input_manifest.json'),
            manifest_sha256=sha(folder/'input_manifest.json'),working_directory=str(target),command=cmd,status='DRY_RUN_VERIFIED'))
    return plan

def complete(folder,job,rc):
    sta=folder/(job+'.sta');odb=folder/(job+'.odb')
    checks=dict(returncode_zero=rc==0,successful_new_STA=sta.is_file() and 'THE ANALYSIS HAS COMPLETED SUCCESSFULLY' in sta.read_text(errors='replace'),
        nonempty_new_ODB=odb.is_file() and odb.stat().st_size>0)
    return all(checks.values()),checks

def main():
    p=argparse.ArgumentParser();p.add_argument('--runs',required=True);p.add_argument('--work',required=True)
    p.add_argument('--abaqus',required=True);p.add_argument('--jobs',nargs='+',required=True)
    p.add_argument('--cpus',type=int,default=8);p.add_argument('--memory-mib',type=int,default=7168)
    p.add_argument('--execute',action='store_true');p.add_argument('--receipt',required=True);a=p.parse_args()
    plan=prepare(a.runs,a.work,a.abaqus,a.jobs,a.cpus,a.memory_mib)
    result=dict(created_utc=datetime.now(timezone.utc).isoformat(),executed=a.execute,source_sha256=sha(__file__),jobs=[],
        status='PASS',scope='Dry run checks hashes, no includes, restart order, and fresh work directories. No solver has run.')
    for rec in plan:
        if a.execute:
            target=Path(rec['working_directory']);target.mkdir(parents=True,exist_ok=True)
            if any(target.iterdir()):raise ValueError('Replay directory changed after preflight')
            for source in [rec['source'],rec['manifest']]:shutil.copy2(source,target/Path(source).name)
            start=time.perf_counter()
            with (target/'replay_console.txt').open('w') as log:
                run=subprocess.run(rec['command'],cwd=target,stdout=log,stderr=subprocess.STDOUT)
            passed,checks=complete(target,rec['job'],run.returncode)
            rec.update(status='SOLVER_COMPLETE' if passed else 'SOLVER_FAILED',returncode=run.returncode,
                elapsed_seconds=time.perf_counter()-start,checks=checks,
                outputs=[dict(name=q.name,bytes=q.stat().st_size,sha256=sha(q)) for q in sorted(target.iterdir()) if q.is_file() and q.suffix!='.lck'])
            result['scope']='Fresh replay requiring zero return code, newly generated successful STA and nonempty ODB.'
            result['jobs'].append(rec)
            if not passed:result['status']='FAIL';break
        else:result['jobs'].append(rec)
    Path(a.receipt).write_text(json.dumps(result,indent=2),encoding='utf-8')
    print(json.dumps(result,indent=2));return 0 if result['status']=='PASS' else 1

if __name__=='__main__':sys.exit(main())
