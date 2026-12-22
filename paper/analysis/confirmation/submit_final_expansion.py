"""Submit the agreed six-question 250-patient expansion with fixed 125 prefixes.

Preparation is a whole-array prerequisite. Global afterok dependencies avoid
per-index aftercorr failures observed in the initial run. One fresh prepared
patient is checked across all six questions before main arrays are released.
"""
import argparse
import json
from pathlib import Path
import shlex
import subprocess


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--workspace',type=Path,required=True);p.add_argument('--inputs',type=Path,required=True)
    p.add_argument('--old-inputs',type=Path,required=True);p.add_argument('--parent-run',type=Path,required=True)
    p.add_argument('--account',required=True);p.add_argument('--partition',default='low');p.add_argument('--qos',default='scavenger')
    p.add_argument('--boost-lib',type=Path,required=True);p.add_argument('--tag',default='final-six-250-v1');p.add_argument('--submit',action='store_true')
    args=p.parse_args();w=args.workspace.resolve();root=w/'pdac-paper';run=w/'runs'/args.tag;scripts=run/'slurm';scripts.mkdir(parents=True,exist_ok=True)
    quote=lambda x:shlex.quote(str(x));python=quote(w/'.venv/bin/python');catalog=args.inputs/'parent_catalog.json'
    common=f'''set -euo pipefail
export MODEL_ROOT={quote(w/'qspio-pdac')}
export LD_LIBRARY_PATH={quote(args.boost_lib)}:${{LD_LIBRARY_PATH:-}}
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export MPLCONFIGDIR={quote(w/'cache/matplotlib')}
export XDG_CACHE_HOME={quote(w/'cache')}
cd {quote(root)}
'''
    def write(name,body,array=None,hours=24,cpus=4):
        header=f'''#!/bin/bash -l
#SBATCH --job-name=pdac-250-{name}
#SBATCH --account={args.account}
#SBATCH --partition={args.partition}
#SBATCH --qos={args.qos}
#SBATCH --cpus-per-task={cpus}
#SBATCH --mem=8G
#SBATCH --time={hours}:00:00
#SBATCH --output={w}/logs/{args.tag}-{name}-%A_%a.log
'''
        if array:header+=f'#SBATCH --array={array}\n'
        path=scripts/f'{name}.sbatch';path.write_text(header+common+body+'\n');return path
    setup=write('catalog',f'{python} -m paper.analysis.confirmation.prepare_final_expansion catalog --inputs {quote(args.inputs)} --parent-run {quote(args.parent_run)} --output {quote(catalog)}',hours=1,cpus=1)
    prep=write('prepare',f'{python} -m paper.analysis.confirmation.prepare_final_expansion prepare --inputs {quote(args.inputs)} --old-inputs {quote(args.old_inputs)} --parent-catalog {quote(catalog)} --population "$SLURM_ARRAY_TASK_ID" --output {quote(run/"patients")}/"$SLURM_ARRAY_TASK_ID" --workers 4',array='0-99%12',hours=24)
    def command(q,pop,smoke=False):
        return f'{python} -m paper.analysis.confirmation.run_final_expansion --selection {quote(run/"patients")}/{pop}/selection.json --parent-catalog {quote(catalog)} --question {q} --work-dir {quote(run/"shared-cache")}/{pop} --output-dir {quote(run/("smoke-results" if smoke else "results")/f"q{q}")}/{pop} --workers 4'+(' --limit-new 1' if smoke else '')
    check=f'''{python} - <<'PY_CHECK'
import json,pathlib
root=pathlib.Path({str(run/'smoke-results')!r})
for q in range(1,7):
 s=json.loads((root/f'q{{q}}'/'0/status.json').read_text())
 assert s['n_new']==1 and s['n_successful_new']==1 and s['n_new_failures']==0 and s['new_numerical_controls_pass'],s
print('All six fresh-patient expansion controls passed')
PY_CHECK'''
    smoke=write('smoke','\n'.join(command(q,'0',True) for q in range(1,7))+'\n'+check,hours=2)
    jobs=[write(f'q{q}',command(q,'"$SLURM_ARRAY_TASK_ID"'),array='0-99%4',hours=24) for q in range(1,7)]
    aggregate=write('summarize',f'{python} -m paper.analysis.confirmation.summarize_final_six --run-root {quote(run)}',hours=2,cpus=1)
    path=scripts/'submission.json'
    if path.exists():raise ValueError('submission receipt exists; refuse duplicate submission')
    receipt=dict(tag=args.tag,run_root=str(run),inputs=str(args.inputs),parent_run=str(args.parent_run),nested_patient_sizes=[20,40,60,125,250],jobs={})
    if args.submit:
        def submit(script,dependency=None):
            cmd=['sbatch','--parsable']
            if dependency:cmd+=['--dependency='+dependency]
            cmd.append(str(script));job=subprocess.check_output(cmd,text=True).strip().split(';')[0]
            receipt['jobs'][script.stem]=job;path.write_text(json.dumps(receipt,indent=2)+'\n');return job
        setup_id=submit(setup);prep_id=submit(prep,'afterok:'+setup_id)
        smoke_id=submit(smoke,'afterok:'+prep_id)
        question_ids=[submit(j,'afterok:'+smoke_id) for j in jobs]
        submit(aggregate,'afterany:'+':'.join(question_ids))
    else:path=scripts/'preview.json'
    path.write_text(json.dumps(receipt,indent=2)+'\n');print(json.dumps(receipt,indent=2))


if __name__=='__main__':main()
