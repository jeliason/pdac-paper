"""Reuse an existing frozen patient selection under a new experiment protocol."""
import argparse
import copy
import hashlib
import json
from pathlib import Path


def extend_selection(source,protocol):
    previous=source['protocol']
    for key in ('population_selection','draws_per_fitting_run','patients_per_population','random_seed','exclude_population_ids'):
        if previous.get(key)!=protocol.get(key):raise ValueError(f'extension changes selection rule: {key}')
    result=copy.deepcopy(source)
    result['protocol']=protocol
    return result


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--source',type=Path,required=True)
    p.add_argument('--protocol',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True)
    args=p.parse_args()
    selection=extend_selection(json.loads(args.source.read_text()),json.loads(args.protocol.read_text()))
    selection['parent_selection_sha256']=hashlib.sha256(args.source.read_bytes()).hexdigest()
    selection['protocol_sha256']=hashlib.sha256(args.protocol.read_bytes()).hexdigest()
    selection['extension_script_sha256']=hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    text=json.dumps(selection,indent=2,allow_nan=False)+'\n'
    if args.output.exists() and args.output.read_text()!=text:raise SystemExit('Existing selection differs. Choose a new filename.')
    args.output.parent.mkdir(parents=True,exist_ok=True);args.output.write_text(text)
    print(args.output)


if __name__=='__main__':main()
