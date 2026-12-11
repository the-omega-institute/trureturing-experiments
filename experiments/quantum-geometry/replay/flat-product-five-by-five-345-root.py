"""Regenerate a complete audited exact root cover in independent subtree jobs."""
import argparse
from collections import Counter
from fractions import Fraction as Q
from hashlib import sha256
import json
from math import prod
import multiprocessing as mp
from pathlib import Path
import runpy
import sys

here = Path(__file__).resolve().parent
driver_path = here/'flat-product-five-by-five-rational-cover.py'
assert sha256(driver_path.read_bytes()).hexdigest() == '9cf9d58385476128442bf64d730b400c0d08967332666a0043c8fd95151036bf'
driver = runpy.run_path(str(driver_path))['main'].__globals__
audit = runpy.run_path(str(here/'flat-product-five-by-five-345-partition.py'))
frontier = runpy.run_path(str(here/'flat-product-five-by-five-345-frontier.py'))
GRID = driver['GRID']
ROOT = frontier['ROOT']
children = frontier['children']
cell_cert = frontier['cell_cert']
save = frontier['save']
interval_partition = audit['interval_partition']
ETA_325 = Q(13, 4000)
landed = driver['exclusion']
cover_beta = driver['cover_beta']
paired_gram_excluded = driver['paired_gram_excluded']
third_slice_cut = driver['third_slice_cut']
skew_loss_cut = driver['skew_loss_cut']
cover_delta = driver['cover_delta']
stability_excluded = driver['stability_excluded']
loss_cells, beta_cells = [], []
loss_covers = beta_covers = 0


def record_third(*values, **options):
    result = third_slice_cut(*values, **options)
    if result is not None:
        loss_cells.append(values[7:9])
    return result


def record_skew(*values, **options):
    result = skew_loss_cut(*values, **options)
    if result is not None:
        loss_cells.append(values[6:8])
    return result


def record_beta(*values, **options):
    result = paired_gram_excluded(*values, **options)
    if result:
        beta_cells.append(values[8:10])
    return result


def audit_beta(*values, **options):
    global beta_covers
    beta_cells.clear()
    closed = cover_beta(*values, **options)
    if closed:
        interval_partition(0, values[5], beta_cells)
        beta_covers += 1
    return closed


def record_loss_direct(sl, sh, q_hi, lo, threshold):
    result = stability_excluded(sl, sh, q_hi, lo, threshold)
    if result:
        bounds = sys._getframe(1).f_locals
        assert bounds['lo'] == lo
        loss_cells.append((lo,bounds['hi']))
    return result


def audit_delta(*values, **options):
    global loss_covers
    loss_cells.clear()
    driver['stability_excluded'] = record_loss_direct
    try:
        reason = cover_delta(*values, **options)
    finally:
        driver['stability_excluded'] = stability_excluded
    if reason is not None:
        interval_partition(0, values[1]-values[4], loss_cells)
        loss_covers += 1
    return reason


driver.update(cover_delta=audit_delta, cover_beta=audit_beta,
              third_slice_cut=record_third, skew_loss_cut=record_skew,
              paired_gram_excluded=record_beta)


def traverse(job):
    global loss_covers, beta_covers
    box, start_depth, max_depth, eta, reverse = job
    loss_covers = beta_covers = 0
    scaled = eta*GRID
    assert scaled.denominator == 1
    eps = scaled.numerator
    enclose = frontier['load_enclosure']('plane' if eta == ETA_325 else None)
    pending = [(box,start_depth)]
    leaves = []
    projectors = []
    unresolved = []
    options = dict(refined=True, paired=True, weighted_trace=True, combined=True,
                   cross_frame=True, orthogonal_error=True, reverse=reverse,
                   stability=True, geometric=True, collision=True, lift=True)
    while pending:
        cell, depth = pending.pop()
        # The R107 test is cheap on small cells and incorporates the shared loss.
        reason = None
        if depth >= 23:
            cert = cell_cert(cell, eta, 3 if depth < 29 else 6, reverse, enclose=enclose)
            if cert is not None:
                projectors.append([cell,*cert])
                reason = {'spectral-floor':259,'energy-corner':260,'projector-support':261}[cert[0]]
        if reason is None:
            reason = landed(cell, eps, inner_depth=8, **options)
        if reason is not None:
            leaves.append((cell,reason))
        elif depth == max_depth:
            leaves.append((cell,-1))
            unresolved.append(cell)
        else:
            pair = [(c,depth+1) for c in children(cell)]
            pending.extend(pair if reverse else reversed(pair))
    assert sum(prod(h-l for l,h in zip(b[::2],b[1::2])) for b,_ in leaves) == prod(h-l for l,h in zip(box[::2],box[1::2]))
    return leaves, projectors, unresolved, loss_covers, beta_covers


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--eta', type=Q, required=True)
    p.add_argument('--output',type=Path,required=True)
    p.add_argument('--workers',type=int,default=6)
    p.add_argument('--outer-depth',type=int,default=30)
    p.add_argument('--reverse',action='store_true')
    args=p.parse_args()
    assert args.outer_depth>=10 and args.workers>=1
    assert args.eta in (Q(69, 20000), ETA_325), "Use a registered continuation threshold"
    driver['check_guard_constants']()
    initial = [(ROOT,0)]
    # At depth ten there are 1024 subtrees, enough to balance the work.
    for _ in range(10):
        initial = [(child,d+1) for box,d in initial for child in children(box)]
    assert len(initial)==1024
    jobs = [(b,d,args.outer_depth,args.eta,args.reverse) for b,d in initial]
    if args.reverse:
        jobs.reverse()
    leaves, projectors, unresolved = {}, [], []
    lc=bc=0
    with mp.Pool(args.workers) as pool:
        for n,(batch,pc,uc,l,b) in enumerate(pool.imap_unordered(traverse,jobs,chunksize=1),1):
            for cell,reason in batch:
                assert cell not in leaves
                leaves[cell]=reason
            projectors.extend(pc)
            unresolved.extend(uc)
            lc+=l
            bc+=b
            if n%32==0:
                print(f'progress jobs={n}/1024 leaves={len(leaves)} projectors={len(projectors)} remaining={len(unresolved)}',flush=True)
    assert lc>0 and bc>0
    audit['partition'](GRID, leaves)
    assert sorted(b for b,r in leaves.items() if r == -1)==sorted(unresolved)
    assert sorted(b for b,r in leaves.items() if r in (259,260,261))==sorted(tuple(row[0]) for row in projectors)
    args.output.mkdir()
    if args.eta != ETA_325:
        save(args.output/'root-partition.json', sorted((*box, reason) for box, reason in leaves.items()))
    grid_fields={'grid':GRID,'eta':str(args.eta)}
    projectors.sort()
    counts=Counter(row[1] for row in projectors)
    summary={**grid_fields,'threshold_inclusive':str(19+args.eta),'source_eta':str(args.eta),
             'source_count':len(projectors),'closed':dict(counts),'remaining':0,
             'new_outer_depth':0,'max_simplex_depth':6,'remaining_volume_of_root':'0',
             'simplex_leaves':sum(len(row[3]) for row in projectors),
             'minimum_margins':{r:str(min(Q(row[2]) for row in projectors if row[1]==r)) for r in counts},
             'source_sha256':save(args.output/'projector-source.json',{**grid_fields,'cells':[row[0] for row in projectors]}),
             'certificates_sha256':save(args.output/'certificates.json',projectors),
             'remaining_sha256':save(args.output/'remaining.json',{**grid_fields,'cells':[]})}
    save(args.output/'report.json',summary)
    root_remainder=save(args.output/'root-remaining.json',{**grid_fields,'cells':sorted(unresolved)})
    partition_digest=sha256(json.dumps(sorted((*box,reason) for box,reason in leaves.items()),separators=(',',':')).encode()).hexdigest()
    root_summary={**grid_fields,'threshold_inclusive':str(19+args.eta),'outer_depth':args.outer_depth,
                  'leaves':len(leaves),'splits':len(leaves)-1,'closed':len(leaves)-len(unresolved),
                  'reasons':dict(sorted(Counter(leaves.values()).items())),
                  'remaining':len(unresolved),'remaining_sha256':root_remainder,
                  'partition_sha256':partition_digest,
                  'loss_covers':lc,'overlap_covers':bc,'projector_certificates':len(projectors),
                  'integer_volume':sum(prod(h-l for l,h in zip(b[::2],b[1::2])) for b in leaves)}
    save(args.output/'root-report.json',root_summary)
    print(json.dumps(root_summary,indent=2,sort_keys=True))
    return bool(unresolved)


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Assertions required')
    raise SystemExit(main())
