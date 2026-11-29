"""Freeze a device-neutral run order and score matched, completed IQM blocks offline.

No device connection or credit expenditure. Rows from actual jobs require their own
raw-record archive, calibration set, observed shot counts, and frozen plan hashes.
"""
import argparse
from collections import defaultdict
from copy import deepcopy
from datetime import datetime, timedelta, timezone
from hashlib import sha256
import json
from pathlib import Path, PureWindowsPath
from tempfile import TemporaryDirectory
from statistics import mean
import numpy as np

HERE=Path(__file__).resolve().parent
SCHEDULE=HERE/'iqm-schedule.json'
B=12000


def save(path,data):
    path.write_text(json.dumps(data,indent=2,allow_nan=False)+'\n')


def make_schedule():
    rows=json.loads((HERE.parent/'joint-confirmation/holdout.json').read_text())['cases']
    chosen=[r for r in rows if r['width']==6 and r['query']][:4]
    eight=[r for r in rows if r['width']==8 and r['feasible']]
    chosen+= [next(r for r in eight if r['seed']!=487008151), next(r for r in eight if r['seed']==487008151)]
    cases=[{k:r[k] for k in ('width','seed','ideal')} for r in chosen]
    rng=np.random.default_rng(2911202662)
    runs=[]
    for epoch in range(1,4):
        tiles=[]
        for c in cases:
            arms=['D','S','J','P'] if c['width']==6 else ['D','S','J']
            base=list(rng.permutation(arms))
            for rep,offset in enumerate(rng.permutation(len(base)),1):
                arm_order=base[offset:]+base[:offset]
                tile=[dict(block=epoch,seed=c['seed'],width=c['width'],rep=rep,policy=arm) for arm in arm_order]
                tiles.append(tile)
        for i in rng.permutation(len(tiles)):
            for run in tiles[i]:
                runs.append(dict(run_id=len(runs)+1,**run))
    assert len(runs)==246
    return dict(status='prospective, no IQM observations',budget_per_run=B,
                required_shots=len(runs)*B,cases=cases,runs=runs)


ROLES={'D':('full_z',), 'S':('fragments','separate_z'),
       'J':('fragments','full_z'), 'P':('fragments','full_z')}


def utc_time(value):
    if not isinstance(value,str):
        raise ValueError('Execution time must be ISO 8601 with a timezone')
    dt=datetime.fromisoformat(value)
    if dt.utcoffset() is None: raise ValueError('Time zone missing')
    return dt.astimezone(timezone.utc)


def evidence_file(root,relative,expected_hash):
    if (not isinstance(relative,str) or not relative.strip() or
            Path(relative).is_absolute() or PureWindowsPath(relative).drive or
            '\\' in relative or '..' in Path(relative).parts):
        raise ValueError('Expected a relative evidence path without traversal')
    if (not isinstance(expected_hash,str) or len(expected_hash)!=64 or
            any(c not in '0123456789abcdef' for c in expected_hash)):
        raise ValueError('Invalid SHA-256 digest')
    try:
        path=(root/relative).resolve(strict=True)
        if not path.is_relative_to(root) or not path.is_file():
            raise ValueError('Evidence must be an in-root regular file')
        with path.open('rb') as src:
            actual=sha256()
            for chunk in iter(lambda:src.read(1024*1024),b''): actual.update(chunk)
    except (OSError,RuntimeError) as exc:
        raise ValueError('Cannot read declared evidence') from exc
    if actual.hexdigest()!=expected_hash:
        raise ValueError('SHA-256 mismatch for '+relative)
    return path


def verify_plans(schedule,frozen,root):
    seeds={str(c['seed']) for c in schedule['cases']}
    if (not isinstance(frozen['backend'],str) or not frozen['backend'].strip() or
            set(frozen['seeds'])!=seeds):
        raise ValueError('Frozen backend and seed set required')
    expected={}
    for seed,entries in frozen['seeds'].items():
        if set(entries)!={'layout','full_z','fragments','separate_z'}:
            raise ValueError('Incomplete frozen plan declaration')
        for key,a in entries.items():
            evidence_file(root,a['path'],a['sha256'])
        expected[int(seed)]={k:a['sha256'] for k,a in entries.items()}
    return expected


def score(schedule,records,evidence_root,frozen_plans):
    root=Path(evidence_root).resolve(strict=True)
    if not root.is_dir():raise ValueError('Expected an evidence directory')
    frozen=verify_plans(schedule,frozen_plans,root)
    plan={r['run_id']:r for r in schedule['runs']}
    ideal={c['seed']:c['ideal'] for c in schedule['cases']}
    if (any(type(r['run_id'])!=int for r in records) or
            sorted(r['run_id'] for r in records)!=sorted(plan)):
        raise ValueError('Expected each scheduled run exactly once')
    epochs=defaultdict(set); tiles=defaultdict(dict)
    times={}; seen_jobs=set(); seen_files=set()
    for r in records:
        info=plan[r['run_id']]
        block,seed,w,rep,arm=[info[k] for k in ('block','seed','width','rep','policy')]
        if any(info[k]!=r[k] for k in ('block','seed','width','rep','policy')):
            raise ValueError('Order/identity mismatch')
        if (r['backend']!=frozen_plans['backend'] or
                not isinstance(r['calibration_set_id'],str) or not r['calibration_set_id'].strip()):
            raise ValueError('Single frozen backend and calibration identity required')
        job_ids=r['job_ids']
        if (not isinstance(job_ids,list) or not job_ids or
                any(not isinstance(x,str) or x.strip()!=x or not x for x in job_ids) or
                len(set(job_ids))!=len(job_ids) or seen_jobs.intersection(job_ids)):
            raise ValueError('Each provider job ID must belong to exactly one run')
        seen_jobs.update(job_ids)
        raw=evidence_file(root,r['raw_path'],r['raw_sha256'])
        if raw in seen_files:raise ValueError('Raw evidence archive reused across runs')
        seen_files.add(raw)
        start,end=utc_time(r['execution_start']),utc_time(r['execution_end'])
        if end<=start:raise ValueError('Execution interval must have positive duration')
        times[r['run_id']]=(start,end)
        epochs[block].add(r['calibration_set_id'])
        required={role:frozen[seed][role] for role in ROLES[arm]}
        if r['layout_sha256']!=frozen[seed]['layout'] or r['program_sha256']!=required:
            raise ValueError('Compiled components or layout differ from frozen plan')
        expected=256 if arm=='P' else 0
        if (type(r['pilot_shots'])!=int or type(r['main_shots'])!=int or
                r['pilot_shots']!=expected or r['main_shots']!=B-expected):
            raise ValueError('Actual ledger does not match 12000-shot budget')
        if arm=='P':
            k=r['pilot_positive']
            if type(k)!=int or not 0<=k<=256 or r['branch']!=('D' if k<=162 else 'J'):
                raise ValueError('Pilot routing mismatch')
        elif r['branch']!=arm: raise ValueError('Arm mismatch')
        z,m=ideal[seed]
        def err(a,b):
            risk=((a-z)**2+(b-m)**2)/2
            if not np.isfinite(risk): raise ValueError('Nonfinite loss')
            return risk
        target=tiles[block,w,seed,rep]
        target[arm]=err(r['endpoint'],r['magnetization'])
        if arm=='J':
            target['blend']=err((1-(.08 if w==6 else 0))*r['endpoint']+(.08 if w==6 else 0)*r['full_zz'],r['magnetization'])
            target['thin']=err(r['endpoint'],r['thin_magnetization'])
    if any(len(v)!=1 for v in epochs.values()) or len(set.union(*epochs.values()))!=3:
        raise ValueError('Three distinct, internally constant calibration blocks required')
    ordered=[times[i] for i in sorted(plan)]
    for (start,end),(next_start,_) in zip(ordered,ordered[1:]):
        if next_start<=start or next_start<end:
            raise ValueError('Run intervals overlap, tie, or violate manifest order')
    buckets=defaultdict(list)
    for (epoch,w,_,_),v in tiles.items():
        for a,b in [('J','S'),('J','D'),('J','thin'),('thin','S'),('blend','J')]+([('P','J')] if w==6 else []):
            buckets[epoch,w,a,b].append(v[a]-v[b])
    return {f'block{epoch}-{w}q-{a}_minus_{b}':dict(paired_runs=len(vals),mean_gap=mean(vals))
            for (epoch,w,a,b),vals in buckets.items()}


def self_check(schedule):
    """Use ephemeral synthetic bytes, including failing provenance examples."""
    with TemporaryDirectory() as tmp:
        root=Path(tmp)
        def put(name,contents):
            (root/name).write_bytes(contents)
            return dict(path=name,sha256=sha256(contents).hexdigest())
        roles=('layout','full_z','fragments','separate_z')
        plans=dict(backend='fixture',seeds={str(c['seed']):{
            role:put(f"{c['seed']}-{role}.json",json.dumps([c['seed'],role]).encode())
            for role in roles} for c in schedule['cases']})
        records=[]
        for row in schedule['runs']:
            i=row['run_id']; arm=row['policy']; seed=row['seed']
            raw=put(f'raw-{i}.json',json.dumps({'fixture':i}).encode())
            pilot=256 if arm=='P' else 0
            start=datetime(2026,1,row['block'],tzinfo=timezone.utc)+timedelta(seconds=2*i)
            f=plans['seeds'][str(seed)]
            records.append(dict(**row,backend='fixture',calibration_set_id=str(row['block']),
                job_ids=[f'test-{i}'],raw_path=raw['path'],raw_sha256=raw['sha256'],
                execution_start=start.isoformat(),execution_end=(start+timedelta(seconds=1)).isoformat(),
                layout_sha256=f['layout']['sha256'],program_sha256={k:f[k]['sha256'] for k in ROLES[arm]},
                pilot_shots=pilot,main_shots=B-pilot,pilot_positive=160,branch='D' if pilot else arm,
                endpoint=.3,magnetization=.5,full_zz=.4,thin_magnetization=.48))
        result=score(schedule,records,root,plans)
        assert len(result)==33 and all(v['mean_gap']==0 for k,v in result.items() if k.endswith('J_minus_S'))
        def reject(edits):
            changed=deepcopy(records)
            changed[1].update(edits)
            try: score(schedule,changed,root,plans)
            except ValueError:return
            raise AssertionError(f'Corrupt fixture passed: {edits}')
        reject({'main_shots':-1})
        reject({'job_ids':records[0]['job_ids']})
        reject({'job_ids':['same','same']})
        reject({'execution_start':records[0]['execution_start']})
        reject({'execution_start':records[0]['execution_start'].replace('+00:00','')})
        reject({'execution_end':records[1]['execution_start']})
        reject({'execution_start':(utc_time(records[0]['execution_end'])-timedelta(milliseconds=1)).isoformat()})
        reject({'raw_sha256':'0'*64})
        reject({'raw_path':'../outside'})
        reject({'raw_path':str(root/'raw-1.json')})
        reject({'raw_path':records[0]['raw_path'],'raw_sha256':records[0]['raw_sha256']})
        reject({'layout_sha256':'e'*64})
        reject({'program_sha256':{}})
        with TemporaryDirectory() as outer:
            outside=Path(outer)/'outside'
            outside.write_bytes(b'off-root')
            (root/'escape-link').symlink_to(outside)
            reject({'raw_path':'escape-link','raw_sha256':sha256(b'off-root').hexdigest()})
        damaged=deepcopy(plans)
        seed=str(records[0]['seed'])
        damaged['seeds'][seed]['full_z']['sha256']='1'*64
        try:score(schedule,records,root,damaged)
        except ValueError:pass
        else:raise AssertionError('Bad frozen program bytes passed')
        (root/records[1]['raw_path']).write_bytes(b'tampered')
        reject({})


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--records',type=Path)
    parser.add_argument('--output',type=Path)
    parser.add_argument('--evidence-root',type=Path)
    parser.add_argument('--frozen-plans',type=Path)
    args=parser.parse_args()
    if args.records:
        if not all((args.output,args.evidence_root,args.frozen_plans)):
            parser.error('--records requires --output, --evidence-root and --frozen-plans')
        result=score(json.loads(SCHEDULE.read_text()),json.loads(args.records.read_text()),
                     args.evidence_root,json.loads(args.frozen_plans.read_text()))
        save(args.output,result)
    else:
        if any((args.output,args.evidence_root,args.frozen_plans)):
            parser.error('Provide --records for scoring')
        schedule=make_schedule()
        self_check(schedule)
        if SCHEDULE.exists():
            if json.loads(SCHEDULE.read_text())!=schedule:
                raise ValueError('Existing schedule differs from the deterministic design')
        else:save(SCHEDULE,schedule)
        print(len(schedule['runs']),schedule['required_shots'],'offline self-check passed')
