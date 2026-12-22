"""Write and optionally submit the final six experiments as Slurm arrays.

Example: python -m paper.analysis.confirmation.submit_final_six
  --workspace /path/to/pdac-final-analysis --inputs /path/to/frozen-inputs
  --account apopel1 --partition low --qos scavenger --submit

Build and one-patient controls gate all six arrays. A per-population preparation
array creates shared states. aftercorr dependencies release a population only
when its own preparation succeeds. Each question uses the same shared branch
cache, protected by file locks. Generated scripts and receipts are private outputs.
"""
from __future__ import annotations
import argparse
import json
from pathlib import Path
import shlex
import subprocess


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--workspace',type=Path,required=True);p.add_argument('--inputs',type=Path,required=True)
    p.add_argument('--account',required=True);p.add_argument('--partition',default='low');p.add_argument('--qos',default='scavenger')
    p.add_argument('--tag',default='final-six-v1');p.add_argument('--parallel-per-question',type=int,default=4)
    p.add_argument('--boost-lib',type=Path);p.add_argument('--submit',action='store_true')
    args=p.parse_args();w=args.workspace.resolve(); root=w/'pdac-paper';out=w/'runs'/args.tag
    scripts=out/'slurm';scripts.mkdir(parents=True,exist_ok=True);(w/'logs').mkdir(exist_ok=True)
    quote=lambda x:shlex.quote(str(x));python=quote(w/'.venv/bin/python')
    common=f'''set -euo pipefail
export MODEL_ROOT={quote(w/'qspio-pdac')}
export MPLCONFIGDIR={quote(w/'cache/matplotlib')}
export XDG_CACHE_HOME={quote(w/'cache')}
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
cd {quote(root)}
'''
    if args.boost_lib:common+='export LD_LIBRARY_PATH='+quote(args.boost_lib)+':${LD_LIBRARY_PATH:-}\n'
    def script(name,body,array=None,hours=24,cpus=4):
        header=f'''#!/bin/bash -l
#SBATCH --job-name=pdac-{name}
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
    build=script('build',f'{python} -m paper.analysis.native.build_final_mechanism_runner\n{python} -m pytest -q tests/analysis/test_final_experiments.py tests/analysis/test_native_link.py',hours=1)
    prep=script('prepare',f'{python} -m paper.analysis.confirmation.prepare_final_patients prepare --inputs {quote(args.inputs)} --population "$SLURM_ARRAY_TASK_ID" --output {quote(out/"patients")}/"$SLURM_ARRAY_TASK_ID" --workers 4',array='0-99%12',hours=4)
    def command(q,pop,smoke=False):
        cmd=f'{python} -m paper.analysis.confirmation.final_experiments --selection {quote(out/"patients")}/{pop}/selection.json --theta {quote(args.inputs/"theta.csv")} --question {q} --work-dir {quote(out/("smoke-cache" if smoke else "shared-cache"))}/{pop} --output-dir {quote(out/("smoke-results" if smoke else "results")/f"q{q}")}/{pop} --workers 4'
        return cmd+(' --limit-patients 1' if smoke else '')
    smoke=script('smoke','\n'.join(command(q,'7',True) for q in range(1,7)),hours=2)
    questions=[script(f'q{q}',command(q,'"$SLURM_ARRAY_TASK_ID"'),array=f'0-99%{args.parallel_per_question}') for q in range(1,7)]
    aggregate=script('summarize',f'{python} -m paper.analysis.confirmation.summarize_final_six --run-root {quote(out)}',hours=1,cpus=1)
    receipt=dict(workspace=str(w),inputs=str(args.inputs),run_root=str(out),scripts=[str(x) for x in (build,prep,smoke,*questions,aggregate)],jobs={})
    receipt_path=scripts/'submission.json'
    if receipt_path.exists():raise ValueError('submission receipt already exists. Use a new tag to avoid duplicate arrays.')
    if args.submit:
        def submit(path,dependency=None):
            cmd=['sbatch','--parsable']
            if dependency:cmd+=['--dependency='+dependency]
            cmd.append(str(path));job=subprocess.check_output(cmd,text=True).strip().split(';')[0]
            receipt['jobs'][path.stem]=job;receipt_path.write_text(json.dumps(receipt,indent=2)+'\n');return job
        build_id=submit(build);prep_id=submit(prep)
        smoke_id=submit(smoke,f'afterok:{build_id}:{prep_id}_7')
        question_ids=[submit(path,f'afterok:{smoke_id},aftercorr:{prep_id}') for path in questions]
        submit(aggregate,'afterany:'+':'.join(question_ids))
    else:receipt_path=scripts/'preview.json'
    receipt_path.write_text(json.dumps(receipt,indent=2)+'\n');print(json.dumps(receipt,indent=2))


if __name__=='__main__':main()
