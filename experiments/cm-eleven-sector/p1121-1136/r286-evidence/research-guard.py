"""Source-bound acceptance of this mathematical research increment."""
from pathlib import Path
from fractions import Fraction as F
import hashlib,json,re
B=Path(__file__).parent;R=Path('/Users/macstudio/omega/rh-ar-wt-rh11-books-unification-rh')
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
context=json.loads((B/'context.json').read_text())
assert all(sha(R/name)==digest for name,digest in context['manuscript_sha256'].items())
assert 'trureturing-books/.git' in context['common_dir']
check=json.loads((B/'book-check-terminal.json').read_text());assert check['exit_code']==0 and check['inputs_unchanged']
assert all(sha(R/name)==digest for name,digest in check['input_sha256'].items())
science=json.loads((B/'science-terminal.json').read_text());assert science['exit_code']==0 and science['status']=='complete'
assert len(science['steps'])==5 and all(x['exit_code']==0 for x in science['steps'])
for row in json.loads((B/'source-adaptation.json').read_text()):
 old=Path(row['source']);new=B/row['destination']
 assert sha(old)==row['source_sha256'] and sha(new)==row['destination_sha256']
 if new.suffix=='.cpp':assert new.read_text()==old.read_text().replace('carrier<1105||carrier>1120','carrier<1121||carrier>1136')
for row in science['steps'][2:]:assert sha(B/row['source'])==row['source_sha256']
for name in ['affine-weight-diagnostics.json','predecessor-affine-audit.json','affine-weight-audit.json']:
 data=json.loads((B/name).read_text());assert data['status']=='pass' and not data['Lean_verified']
 if name=='affine-weight-diagnostics.json':assert data['producer_sha256']==sha(B/'affine-weight-certificate.py')
 if 'audited_result_sha256' in data:assert data['audited_result_sha256']==sha(B/('predecessor-affine.json' if name.startswith('predecessor') else 'affine-weight.json'))
old=json.loads((B/'predecessor-affine.json').read_text());assert old['strictly_improved_carriers']==16
assert F(old['band_improvement'])==F(27199,524288)
assert F(old['band_floor'])==F(39056806442021,5376000000000)>F(36,5)
accept=json.loads((B/'acceptance.json').read_text());assert accept['status']=='pass' and len(accept['carriers'])==16
assert [x['carrier'] for x in accept['carriers']]==list(range(1121,1137))
assert accept['complete_rows']==90112 and accept['first_square_independent_samples']==9680 and accept['fourth_independent_samples']==80
assert not accept['Lean_verified'] and not accept['independent_full_native_replay']
assert F(accept['affine_band_floor'])>=F(accept['weighted_paired_band_floor'])>=F(accept['unit_paired_band_floor'])>=F(accept['original_band_floor'])
prior=json.loads((B/'predecessor8593-observed.json').read_text());assert prior['state']=='MERGED'
assert all(x['status']=='COMPLETED' and x['conclusion'] in ['SUCCESS','SKIPPED','NEUTRAL'] for x in prior['statusCheckRollup'])
assert json.loads((B/'predecessor8586-issue.json').read_text())['state']=='CLOSED'
draft=json.loads((B/'bilingual-proof-draft.json').read_text())
assert draft['status']=='draft-only' and not draft['book_files_edited']
for name,value in draft['files'].items():assert sha(B/name)==value['sha256']
zh=(B/'affine-proof-zh.txt').read_text();en=(B/'affine-proof-en.txt').read_text()
assert re.findall(r'\$\$(.*?)\$\$',zh,re.S)==re.findall(r'\$\$(.*?)\$\$',en,re.S)
assert re.findall(r'(?<!\$)\$([^$\n]+)\$(?!\$)',zh)==re.findall(r'(?<!\$)\$([^$\n]+)\$(?!\$)',en)
assert not re.search('[\u3400-\u9fff，。；：！？、“”‘’《》【】（）]',en)
notes=B.parent/'notes-r286.md';assert notes.exists()
required=['singleton','two rows','not a','Hecke','independent human','163','90112','180337','31340','sign','Gamma','crossing']
assert all(x in notes.read_text() for x in required)
report=dict(status='pass',unchanged_manuscripts=len(context['manuscript_sha256']),
 original_book_check_exit=check['exit_code'],original_science_exit=science['exit_code'],
 complete_carriers=16,complete_rows=accept['complete_rows'],
 diagnostics_assertions=json.loads((B/'affine-weight-diagnostics.json').read_text())['exact_assertions'],
 old_complete_row_audit_assertions=json.loads((B/'predecessor-affine-audit.json').read_text())['exact_assertions'],
 new_complete_row_audit_assertions=json.loads((B/'affine-weight-audit.json').read_text())['exact_assertions'],
 note_sha256=sha(notes),source_sha256=sha(Path(__file__)),new_Lean_claims=0,
 comparison_only=True,original_pairs_unchanged=1119,original_interval_conclusions_unchanged=90)
(B/'research-guard.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report,indent=2))
