"""Classify the unit-block integer budget at one of the 84 specified actual zeros."""
import argparse
import json
from pathlib import Path
from runpy import run_path

MODEL=run_path(str(Path(__file__).with_name('ch39-square-budget-all-cutoffs.py')))
BASE=MODEL['BASE']


def certify(index):
    cap=MODEL['certify'](index)
    limits=[BASE['classify'](cap['ordinal'],t,cap['cutoff']) for t in (15,21)]
    return dict(index=index,all_large=cap,finite=limits)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('index',type=int,choices=range(1,85))
    print(json.dumps(certify(parser.parse_args().index)))
