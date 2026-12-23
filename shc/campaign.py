#!/usr/bin/env python3
"""Submit independent single-seed cases, then collect after every job terminates."""
import argparse
import fcntl
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
from datetime import datetime, timezone

ROOT=Path(__file__).resolve().parent

def read_json(path):
    return json.loads(path.read_text()) if path.exists() else None

def write_json(path,value):
    temp=path.with_suffix(path.suffix+'.tmp')
    temp.write_text(json.dumps(value,indent=2)+'\n');temp.replace(path)

def complete_md(case):
    log=case/'log.nemd'
    if not (case/'data.final').exists() or not log.exists():return False
    with log.open('rb') as f:
        f.seek(max(0,log.stat().st_size-8192))
        return b'SHC_SAMPLING_COMPLETE' in f.read()

def output_status(case):
    summary=read_json(case/'summary.json')
    if summary is not None:return summary.get('status','ANALYSIS_PRESENT')
    if complete_md(case):return 'MD_DONE_ANALYSIS_NEEDED'
    if any((case/name).exists() for name in ('log.nemd','screen.nemd','trajectory.dump','trajectory.dump.gz')):
        return 'MD_OUTPUT_PRESENT'
    return 'READY'

def active_job(record):
    if not record:return ''
    command=['squeue','--noheader','--jobs',record['job_id'],'--format=%T']
    if record.get('cluster'):command+=['--clusters',record['cluster']]
    result=subprocess.run(command,capture_output=True,text=True)
    if result.returncode:
        if 'Invalid job id' in result.stderr:return ''
        raise RuntimeError('Cannot query squeue: '+result.stderr.strip())
    return result.stdout.strip()

def submit(script,args,logs,name,tasks,dependencies=()):
    cmd=['sbatch','--parsable','--no-requeue','--export=ALL',f'--chdir={ROOT}',
         '--partition='+os.environ.get('SHC_PARTITION','dzacnormal'),
         '--nodes=1',f'--ntasks={tasks}',f'--ntasks-per-node={tasks}','--cpus-per-task=1',
         '--job-name='+name,'--output='+str(logs/(name+'-%j.out')),
         '--error='+str(logs/(name+'-%j.err'))]
    if os.environ.get('SHC_TIME'):cmd+=['--time='+os.environ['SHC_TIME']]
    clusters={r.get('cluster') for r in dependencies if r.get('cluster')}
    if len(clusters)>1:raise RuntimeError('Mixed-cluster dependencies require manual collection')
    if clusters:cmd+=['--clusters='+next(iter(clusters))]
    if dependencies:cmd+=['--dependency=afterany:'+':'.join(sorted({r['job_id'] for r in dependencies},key=int))]
    cmd += [str(ROOT/script),str(ROOT),*[str(a) for a in args]]
    result=subprocess.run(cmd,capture_output=True,text=True)
    if result.returncode:raise RuntimeError('sbatch failed: '+result.stderr.strip())
    if result.stderr.strip():print(result.stderr.strip(),file=sys.stderr)
    match=re.fullmatch(r'(\d+)(?:;([^\s;]+))?',result.stdout.strip())
    if not match:raise RuntimeError('Unexpected sbatch output; inspect scheduler before resubmitting: '+result.stdout)
    return dict(job_id=match[1],cluster=match[2],submitted_at=datetime.now(timezone.utc).isoformat())

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('mode',nargs='?',default='run',choices=['run','post','collect','status','dry-run'])
    mode=parser.parse_args().mode
    root=Path(os.environ.get('SHC_CASE_ROOT',ROOT)).resolve()
    manifest=read_json(root/'manifest.json')
    if not manifest:raise RuntimeError('No cases found. Generate a fresh root with prepare_cases.py first.')
    for item in manifest:
        name=item['name']
        if Path(name).name!=name or not (root/'cases'/name/'case.json').is_file():
            raise RuntimeError('Invalid or missing case: '+name)
    if mode=='dry-run':
        for item in manifest:
            cfg=read_json(root/'cases'/item['name']/'case.json')
            print(f"{item['name']:<30} T={item['temperature_K']} K  d0={item['initial_gap_A']:.7g} A  seed={cfg['velocity_seed']}")
        print(f'{len(manifest)} cases; one node per MD case; automatic collection after all jobs finish.')
        return
    if not shutil.which('squeue'):raise RuntimeError('A Slurm environment is required; squeue is unavailable.')
    if mode=='status':
        for item in manifest:
            case=root/'cases'/item['name'];record=read_json(case/'submission.json')
            state=active_job(record)
            print(f"{item['name']:<30} {state or output_status(case):<28} job={record['job_id'] if record else '-'}")
            progress=read_json(case/'workflow_status.json')
            if progress:
                print(f"  stage={progress.get('stage')} state={progress.get('state')} "
                      f"elapsed={progress.get('elapsed_seconds',0)}s log={progress.get('log')}")
        record=read_json(root/'collection_submission.json')
        if record:print('Collection job:',record['job_id'],active_job(record) or 'not in queue; see logs/results')
        return
    if not shutil.which('sbatch'):raise RuntimeError('sbatch is unavailable.')
    tasks=int(os.environ.get('SHC_TASKS_PER_NODE','64'))
    if tasks<1:raise ValueError('SHC_TASKS_PER_NODE must be positive')
    logs=root/'logs';logs.mkdir(exist_ok=True)
    with (root/'submission.lock').open('a') as lock:
        try:fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        except BlockingIOError:raise RuntimeError('Another submission command is already running.')
        dependencies=[];problems=[];submitted=0
        for item in manifest:
            case=root/'cases'/item['name'];name=item['name']
            record=read_json(case/'submission.json');state=active_job(record)
            if state:
                dependencies.append(record);print(f'Already queued/running: {name} ({record["job_id"]})');continue
            status=output_status(case)
            if mode=='collect':continue
            if mode=='run' and (case/'summary.json').exists():
                print(f'Existing analysis: {name} ({status})');continue
            if complete_md(case):action='post'
            elif mode=='post':
                problems.append(name+': MD is incomplete; no postprocessing submitted');continue
            elif status!='READY':
                problems.append(name+': incomplete MD output; preserve it and use a fresh case root');continue
            else:action='run'
            try:
                new=submit('run_case.slurm',[case,action],logs,name,tasks if action=='run' else 1)
                new.update(mode=action,case=name)
                write_json(case/'submission.json',new)
                dependencies.append(new);submitted+=1
                print(f'Submitted {action}: {name} job={new["job_id"]}',flush=True)
            except Exception as e:
                problems.append(name+': '+str(e));break
        ids=sorted({r['job_id'] for r in dependencies},key=int)
        previous=read_json(root/'collection_submission.json')
        if previous and previous.get('dependencies')==ids and active_job(previous):
            print('Existing automatic collection job:',previous['job_id'])
        else:
            record=submit('run_collect.slurm',[root],logs,'SHC_collect',1,dependencies)
            record['dependencies']=ids;write_json(root/'collection_submission.json',record)
            print('Automatic collection job:',record['job_id'])
        print(f'New case jobs: {submitted}. Results will be written to {root / "results"}')
        if problems:
            for message in problems:print('ATTENTION:',message,file=sys.stderr)
            return 2
    return 0

if __name__=='__main__':
    try:sys.exit(main())
    except Exception as e:
        print(f'STOP: {e}',file=sys.stderr);sys.exit(1)
