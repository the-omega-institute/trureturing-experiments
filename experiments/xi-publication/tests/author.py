"""Compare the original report bytes, runtime bytes and failure-before-replacement behavior."""
from copy import deepcopy
from hashlib import sha256
import importlib.util
import json
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

library, source, paper = (Path(arg).resolve() for arg in sys.argv[1:])
spec = importlib.util.spec_from_file_location("_trureturing_xi_publication", library)
candidate = importlib.util.module_from_spec(spec)
spec.loader.exec_module(candidate)
sys.path.insert(0, str(source))
import xi_quantization as author

original = paper.read_bytes()
assert sha256(original).hexdigest() == "cf8220d31dd7f878e0381b50527198868669ad9e485bdead5618597662817806"
published = json.loads(original.decode().split("```json\n")[1].split("\n```")[0])
with TemporaryDirectory() as temp:
    root = Path(temp)/"host"
    root.mkdir()
    work = Path(temp)/"state"
    work.mkdir()
    expected, actual, runtime = (work/name for name in ("author.md","issued.md","runtime.json"))
    author.publish_report(expected, published)
    candidate.publish(published, root, actual)
    assert actual.read_bytes() == expected.read_bytes() == original
    current = deepcopy(published)
    candidate.finish(current,runtime,root,actual)
    assert current["status"] == "complete" and actual.read_bytes() == original
    assert runtime.read_bytes() == author.state_store.json_bytes(current)
    unicode = deepcopy(published)
    unicode["extra"] = {"ü": ["甲", 2.0, 1e-09, None]}
    author.publish_report(expected, unicode)
    candidate.publish(unicode,root,actual)
    assert actual.read_bytes() == expected.read_bytes()
    previous = actual.read_bytes()
    incomplete=deepcopy(published)
    incomplete.update(status="incomplete",mathematical_status="incomplete")
    candidate.finish(incomplete,runtime,root,actual)
    assert actual.read_bytes()==previous and runtime.read_bytes()==author.state_store.json_bytes(incomplete)
    for status,count in (("complete",0),("publication_unconfirmed",1)):
        refused=deepcopy(published)
        refused["status"]=status
        refused["coverage"]["unresolved_count"]=count
        try:candidate.publish(refused,root,actual)
        except ValueError as e:assert str(e)=="incomplete runs cannot publish/replace a report"
        else:raise AssertionError("expected refusal")
        assert actual.read_bytes()==previous
    for edits,name in (({}, "wrong/report.md"),({"mps":{"executed":False}},"docs/reports/cpu.md"),
                       ({"coverage":{"unresolved_count":0,"requested_interval":[1,20]}},"docs/reports/partial.md")):
        refusal=deepcopy(published)|edits
        candidate.finish(refusal,runtime,root,root/name)
        assert refusal["status"]=="publication_failed" and not (root/name).exists()
        assert "repository reports require a full actual MPS prefix" in refusal["error"]
        assert runtime.read_bytes()==author.state_store.json_bytes(refusal)
    candidate.publish(published,root,root/"docs/reports/full.md")
    assert (root/"docs/reports/full.md").read_bytes()==original
    # The original O_NOFOLLOW temp path refuses a symlink before visibility changes.
    immutable=work/"immutable";immutable.write_bytes(b"intact")
    tmp=work/"issued.md.tmp";tmp.symlink_to(immutable)
    failure=deepcopy(published);candidate.finish(failure,runtime,root,actual)
    assert failure["status"]=="publication_failed" and runtime.read_bytes()==author.state_store.json_bytes(failure)
    assert immutable.read_bytes()==b"intact" and actual.read_bytes()==previous
    tmp.unlink()
    runtime_tmp=work/"runtime.json.tmp";runtime_tmp.symlink_to(immutable)
    won=deepcopy(published);candidate.finish(won,runtime,root,actual)
    assert won["status"]=="recording_failed" and won["runtime_record_error"]
    assert immutable.read_bytes()==b"intact" and actual.read_bytes()==previous
print("Archived Markdown reproduced byte for byte; canonical runtime JSON, Unicode, admission and persistence failures matched")
