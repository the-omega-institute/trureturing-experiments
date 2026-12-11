"""Verify the complete regenerated root, exact tail joins and terminal receipt."""
from fractions import Fraction as Q
from hashlib import sha256
from collections import Counter
import runpy

if not __debug__:
    raise SystemExit("Python assertions must be enabled")
import json
from math import prod
from pathlib import Path

def read(path):
    return json.loads(Path(path).read_bytes())

def digest(path):
    return sha256(Path(path).read_bytes()).hexdigest()

def verified(path):
    assert int(Path(path).read_text()) == 0, path

grid=838860800000
eta=Q(69,20000)
root=read('parallel-345/root-report.json')
projector=read('parallel-345/report.json')
pcheck=read('parallel-345.verify')
tail=read('parallel-345-tail/report.json')
tcheck=read('parallel-345-tail.verify')
fine=read('parallel-345-fine/report.json')
fcheck=read('parallel-345-fine.verify')
final=read('final-cells.json')
assert all(r['grid']==grid and Q(r['eta'])==eta for r in (root,projector,tail,fine,final))
assert all(Q(r['eta'])==eta for r in (pcheck,tcheck,fcheck))
assert root['threshold_inclusive']==str(19+eta)
assert root['integer_volume']==grid**3//8
assert root['leaves']==root['splits']+1==root['closed']+root['remaining']
assert sum(root['reasons'].values())==root['leaves']
assert root['reasons']['-1']==root['remaining']==98
assert root['projector_certificates']==projector['source_count']==pcheck['closed_leaves']
assert pcheck['remaining_leaves']==0 and pcheck['midpoint_splits']==0
assert projector['source_sha256']==digest('parallel-345/projector-source.json')
assert projector['remaining_sha256']==digest('parallel-345/remaining.json')
for report, check, directory in ((tail,tcheck,'parallel-345-tail'),(fine,fcheck,'parallel-345-fine')):
    assert report['source_count']==check['source_cells']
    assert report['remaining']==check['remaining_leaves']
    assert sum(report['closed'].values())==check['closed_leaves']
    assert check['closed_leaves']+check['remaining_leaves']==check['source_cells']+check['midpoint_splits']
    assert report['remaining_sha256']==digest(directory+'/remaining.json')
    assert report['certificates_sha256']==digest(directory+'/certificates.json')
    assert report['simplex_leaves']==check['simplex_leaves']
assert projector['certificates_sha256']==digest('parallel-345/certificates.json')
# Reconstruct the actual root endpoints and reason labels. The digest is
# the original R108 sorted tuple digest, excluding the file's final newline.
root_rows=read('parallel-345/root-partition.json')
assert root_rows==sorted(root_rows)
leaves_by_box={tuple(row[:6]):row[6] for row in root_rows}
assert len(leaves_by_box)==len(root_rows)==root['leaves']
assert sha256(Path('parallel-345/root-partition.json').read_bytes().rstrip(b'\n')).hexdigest()==root['partition_sha256']
assert root['partition_sha256']=='5eb8d9666303f65b87284cb2fd8d7c58c043827bf7d199a46dfee8af11a19954'
partition=runpy.run_path(str(Path(__file__).with_name('flat-product-five-by-five-345-partition.py')))['partition']
partition(grid,leaves_by_box)
assert Counter(leaves_by_box.values())=={int(k):v for k,v in root['reasons'].items()}
reason_codes={'spectral-floor':259,'energy-corner':260,'projector-support':261}
root_certs=read('parallel-345/certificates.json')
assert {tuple(row[0]):reason_codes[row[1]] for row in root_certs}=={b:r for b,r in leaves_by_box.items() if r in reason_codes.values()}
assert sorted(b for b,r in leaves_by_box.items() if r==-1)==list(map(tuple,read('parallel-345/root-remaining.json')['cells']))
assert root['remaining_sha256']==digest('parallel-345/root-remaining.json')==tail['source_sha256']
assert tail['remaining_sha256']==fine['source_sha256']
assert fine['remaining_sha256']==final['source_sha256']
assert root['remaining']==tail['source_count']
assert tail['remaining']==fine['source_count']
assert fine['remaining']==final['closed']==9 and final['remaining']==0
last=read('parallel-345-fine/remaining.json')['cells']
assert len(last)==9
for order in ('forward','reverse'):
    assert [r[0] for r in final[order]]==last
    assert all(reason==131 and loss==1 and overlap>0 for _,reason,loss,overlap in final[order])
assert fcheck['remaining_integer_volume']==sum(prod(h-l for l,h in zip(b[::2],b[1::2])) for b in last)
assert all(int(Path(p).read_text())==1 for p in ('parallel-345.exit','parallel-345-tail.exit','parallel-345-fine.exit'))
for p in ('parallel-345.verify.exit','parallel-345-tail.verify.exit','parallel-345-fine.verify.exit','final-cells.exit'):
    verified(p)
for p in ('parallel-345.stderr','parallel-345-tail.stderr','parallel-345-fine.stderr','parallel-345.verify.stderr','parallel-345-tail.verify.stderr','parallel-345-fine.verify.stderr','final-cells.stderr'):
    assert Path(p).stat().st_size==0, p
assert Path('parallel-345-fine.verify').stat().st_size>0
leaves=root['leaves']+tcheck['midpoint_splits']+fcheck['midpoint_splits']
excluded=root['closed']+tcheck['closed_leaves']+fcheck['closed_leaves']+final['closed']
assert leaves==excluded==62502
# Replace the open endpoints by the verified local descendant partitions,
# consuming precisely the previous open set each time.
for source,directory in (('parallel-345/root-remaining.json','parallel-345-tail'),('parallel-345-tail/remaining.json','parallel-345-fine')):
    parents=list(map(tuple,read(source)['cells']))
    assert sorted(b for b,r in leaves_by_box.items() if r==-1)==parents
    for b in parents:
        assert leaves_by_box.pop(b)==-1
    for b,rule,_,_ in read(directory+'/certificates.json'):
        b=tuple(b)
        assert b not in leaves_by_box
        leaves_by_box[b]=reason_codes[rule]
    for b in read(directory+'/remaining.json')['cells']:
        b=tuple(b)
        assert b not in leaves_by_box
        leaves_by_box[b]=-1
assert sorted(b for b,r in leaves_by_box.items() if r==-1)==list(map(tuple,last))
for b in last:
    assert leaves_by_box[tuple(b)]==-1
    leaves_by_box[tuple(b)]=131
assert len(leaves_by_box)==leaves and all(r>=0 for r in leaves_by_box.values())
partition(grid,leaves_by_box)
complete_rows=sorted((*box,reason) for box,reason in leaves_by_box.items())
complete_digest=sha256(json.dumps(complete_rows,separators=(',',':')).encode()).hexdigest()
Path('complete-partition-digest.json').write_text(json.dumps({'leaves':len(leaves_by_box),'splits':len(leaves_by_box)-1,'partition_sha256':complete_digest,'remaining':0},sort_keys=True,separators=(',',':'))+'\n')
summary=dict(grid=grid,eta=str(eta),inclusive_threshold=str(19+eta),strict_global_upper=str(19+eta),
             original_threshold='38007/2000',improvement=str(Q(38007,2000)-(19+eta)),
             terminal_leaves=leaves,terminal_excluded=excluded,terminal_remaining=0,
             total_splits=leaves-1,
             root_partition_sha256=root['partition_sha256'],
             root_leaves=root['leaves'],root_remaining=root['remaining'],
             first_refinement_splits=tcheck['midpoint_splits'],first_refinement_remaining=tail['remaining'],
             second_refinement_splits=fcheck['midpoint_splits'],second_refinement_remaining=fine['remaining'],
             final_landed_closed=final['closed'],
             simplex_leaves=pcheck['simplex_leaves']+tcheck['simplex_leaves']+fcheck['simplex_leaves'],
             projector_energy_floor_closed=pcheck['closed_leaves']+tcheck['closed_leaves']+fcheck['closed_leaves'],
             checked_landed_loss_covers=root['loss_covers']+sum(r[2] for r in final['forward']),
             checked_landed_overlap_covers=root['overlap_covers']+sum(r[3] for r in final['forward']),
             exact_root_integer_volume=root['integer_volume'])
remaining={'grid':grid,'eta':str(eta),'cells':[]}
Path('global-remaining.json').write_text(json.dumps(remaining,sort_keys=True,separators=(',',':'))+'\n')
summary['remaining_sha256']=digest('global-remaining.json')
Path('global-report.json').write_text(json.dumps(summary,sort_keys=True,separators=(',',':'))+'\n')
assert digest('global-report.json')=='9687aae75c2ec003ec34babe2ffd79ec721b74354fb6cd9b900f3e45cf352c43'
print(json.dumps(summary,indent=2,sort_keys=True))
