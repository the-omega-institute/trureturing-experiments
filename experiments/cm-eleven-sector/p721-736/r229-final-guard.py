"""Bind this research deliverable to actual complete jobs and unchanged source bytes."""
from fractions import Fraction as F
from pathlib import Path
import hashlib,json,re,subprocess

B=Path(__file__).parent
R=Path('/Users/macstudio/omega/rh-ar-wt-rh11-books-unification-rh')
def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()
def read(p):
    return json.loads(p.read_text())
a=read(B/'r229-acceptance.json')
c=read(B/'r229-final-book-check-result.json')
assert a['status']=='pass' and a['lean_verification'] is False
assert a['independent_full_audit'] is False
for name,digest in a['source_hashes'].items():
    assert sha(B/name)==digest,name
for name,digest in a['receipt_hashes'].items():
    assert sha(B/name)==digest,name
audit=read(B/'r229-static-audit.json')
assert audit['lean_verification'] is False
assert audit['independent_complete_numerical_audit'] is False
for name,digest in audit['source_sha256'].items():
    assert sha(B/name)==digest,name
for row in read(B/'r229-native-compile.json'):
    assert row['exit_code']==0 and not row['stderr']
    assert sha(Path(row['command'][-3]))==row['source_sha256']
assert c['exit_code']==0 and c['inputs_unchanged'] and not c['changed_inputs']
for name,digest in c['input_sha256'].items():
    assert sha(R/name)==digest,name
assert sha(B/'r229-final-book-check.log')==c['log_sha256']
assert sha(B/'r229-final-book-check.stderr')==c['stderr_sha256']
log=(B/'r229-final-book-check.log').read_text()
m=re.search(r'check: 1 book\(s\), (\d+) error\(s\), (\d+) warning\(s\)',log)
assert m and int(m[1])==0
head=subprocess.check_output(['git','rev-parse','HEAD'],cwd=R,text=True).strip()
branch=subprocess.check_output(['git','branch','--show-current'],cwd=R,text=True).strip()
assert head==c['base']
assert branch==c['branch']=='docs/rh-ar-rh11-r229-1205-173537'
assert not subprocess.check_output(['git','status','--porcelain'],cwd=R,text=True)
diff=subprocess.run(['git','diff','--check'],cwd=R,capture_output=True,text=True)
assert diff.returncode==0 and not diff.stdout and not diff.stderr
assert [x['carrier'] for x in a['accepted']]==list(range(721,737))
assert F(a['band_mixed_floor'])>F(a['display_floor'])
assert F(a['prefix_floor'])==F(7312209438161,8601600000000)>F(17,20)
assert a['positive_matching_blocks']==735 and a['prefix_dimension']==2*735*5632
assert a['remaining_positive_blocks']==149263
baseline=read(B.parent/'r229-baseline-endpoints.json')
assert baseline['positive_carriers']==719 and baseline['minimum_carrier']==3
assert sha(B.parent/'r227-evidence/r227-acceptance.json')==baseline['prior_acceptance_sha256']
for name,digest in baseline['source_sha256'].items():
    assert sha(R/name)==digest
archive=read(B/'r229-predecessor-814-content-landing.json')
assert archive['status']=='pass' and archive['files']==81 and archive['all_archive_blobs_preserved']
assert read(B/'r229-predecessor-814-landed.json')['state']=='MERGED'
book=read(B/'r229-predecessor-7935-content-landing.json')
assert book['status']=='pass' and book['all_four_checked_files_preserved']
assert len(book['checked_files'])==4
assert read(B/'r229-predecessor-7935-final-observation.json')['state']=='MERGED'
assert read(B/'r229-frozen-anchor.json')['status']=='pass'
assert read(B/'r229-cleanup.json')['status']=='complete'
assert not list(B.glob('r229-rounded-square-p*.bin'))
for name in ['r229-coefficients.npz','r229-block-square','r229-fourth-power']:
    assert not (B/name).exists()
note=B.parent/'notes-r229.md';text=note.read_text()
assert not re.search(r'@[A-Z]+@',text)
for row in a['accepted']:
    line='| '+str(row['carrier'])+' | '+row['Gamma_lower']+' | '+row['norm_upper']+' | '+row['matching_lower']+' |'
    assert text.count(line)==1
for value in [a['band_mixed_floor'],'7312209438161/8601600000000',str(a['prefix_dimension']),
              '149263','ARGUED','tau_0(|p|T)','one crossing debit','719 earlier']:
    assert value in text,value
report=dict(status='pass',book_exit=0,book_errors=0,book_warnings=int(m[2]),
            checked_inputs=len(c['input_sha256']),checked_inputs_unchanged=True,
            accepted_new_carriers=16,earlier_endpoint_pairs_preserved=719,
            minimum_carrier=a['weakest']['carrier'],band_floor=a['band_mixed_floor'],
            prefix_floor=a['prefix_floor'],note_sha256=sha(note),
            arithmetic_acceptance_sha256=sha(B/'r229-acceptance.json'),head=head,branch=branch,
            worktree_clean=True,new_book_commits=0,new_pr=None,lean_verification=False,
            independent_full_audit=False,temporary_matrices_arrays_binaries_removed=True,
            predecessor_book_and_archive_merged_and_content_verified=True)
(B/'r229-final-guard.json').write_text(json.dumps(report,indent=2)+'\n')
print(json.dumps(report,indent=2))
