"""Check the issued grid, comparison and publication components on CPU with no network I/O."""
from fractions import Fraction
from hashlib import sha256
import importlib.util
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest

GRID, METAL, PUBLICATION = (Path(arg).resolve() for arg in sys.argv[1:])
REFERENCE = json.loads(Path(__file__).with_name("reference.json").read_bytes())
BOUNDS = REFERENCE["rational_intervals_a_b_d"]
COARSE = REFERENCE["input_certification"]["coarse_intervals"]
ORDER = ("x", "y", "beta")


def load(path):
    spec = importlib.util.spec_from_file_location(path.name.split(".")[0], path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def grid(intervals, first, last, *, evidence=False, coarse=COARSE, error=None):
    args = [GRID, "--first", str(first), "--last", str(last)]
    if evidence:
        args.append("--evidence")
    requested = {"intervals": intervals, "coarse": coarse} if evidence else intervals
    result = subprocess.run(args, input=json.dumps(requested).encode(), capture_output=True)
    if error:
        assert result.returncode == 2 and not result.stdout and error.encode() in result.stderr, result
        return
    assert result.returncode == 0 and not result.stderr, result
    return json.loads(result.stdout) if evidence else result.stdout


def same(value):
    return dict.fromkeys(ORDER, value)


def triple(x):
    return [x.numerator, x.numerator, x.denominator]


class IssuedComponents(unittest.TestCase):
    def test_closed_endpoint_ambiguity(self):
        for interval, result in (([49,51,100],"unresolved"), ([49,50,100],"unresolved"), ([50,51,100],"1,1,1,singular,singular")):
            self.assertEqual(grid(same(interval),1,1), f"1,{result}\n".encode())

    def test_half_ties_in_both_directions(self):
        for sign in (-1,1):
            records = grid(same([sign,sign,2]),1,3).decode().splitlines()
            for m in [1,3]:
                exact = (m * sign + 1) // 2
                self.assertEqual([exact]*3, list(map(int,records[m-1].split(",")[1:4])))

    def test_principal_minors_and_schur_reconstruction(self):
        for x in (Fraction(-1), Fraction(-1,2), Fraction(), Fraction(1,2), Fraction(1)):
            for y in (Fraction(-1), Fraction(), Fraction(1,2), Fraction(1)):
                bounds = dict(zip(ORDER, (triple(x), triple(y), triple(y))))
                for row in grid(bounds,1,7).decode().splitlines():
                    m,kx,ky,kb,direct,schur=row.split(",")
                    m=int(m)
                    a,b,beta=(Fraction(int(k),m) for k in (kx,ky,kb))
                    minors=(1-a*a,1-b*b,1-2*a*a-b*b+2*a*a*b)
                    expected="indefinite" if min(minors)<0 else ("pd" if min(minors)>0 else "singular")
                    self.assertEqual(expected,direct)
                    reconstructed=a*a+(1-a*a)*beta
                    determinant=(1-reconstructed)*(1+reconstructed-2*a*a)
                    self.assertEqual(determinant,(1-a*a)**2*(1-beta*beta))
                    self.assertEqual("pd" if determinant>0 else "singular",schur)

    def test_actual_negative_witness_and_boundary(self):
        product=grid(BOUNDS,200,200,evidence=True)
        self.assertEqual(product["controls"]["200"]["entrywise"]["determinant"],"-1/40000")
        self.assertEqual(product["controls"]["200"]["entrywise"]["normalized_quadratic_value"],"-1/100")
        self.assertEqual(product["controls"]["200"]["entrywise"]["normalized_vector"],[1,-2,1])
        for m, expected in REFERENCE["controls"].items():
            self.assertEqual(product["controls"][m],{k:v for k,v in expected.items() if k!="mps"})

    def test_missing_resolution_blocks_publication(self):
        bounds=BOUNDS|{"x":[49999999,50000000,100000000]}
        product=grid(bounds,1,4,evidence=True)
        self.assertEqual(product["coverage"]["unresolved_ranges"],[[1,1],[3,3]])
        self.assertEqual(product["coverage"]["completed_intervals"],[[2,2],[4,4]])
        self.assertFalse(product["digest_complete_for_requested_interval"])
        with TemporaryDirectory() as tmp:
            path=Path(tmp)/"old.md"
            path.write_text("existing completed evidence\n")
            with self.assertRaisesRegex(ValueError,"incomplete runs"):
                load(PUBLICATION).publish(product|{"status":"incomplete","mathematical_status":"incomplete"},Path(tmp),path)
            self.assertEqual(path.read_text(),"existing completed evidence\n")

    def test_ordered_serialization(self):
        a=grid(BOUNDS,1,1)
        b=grid(BOUNDS,200,200)
        self.assertEqual(b,b"200,200,199,-200,indefinite,singular\n")
        self.assertEqual(a,b"1,1,1,-1,singular,singular\n")
        self.assertNotEqual(sha256(a+b).digest(),sha256(b+a).digest())
        self.assertEqual(sha256(b).hexdigest(),grid(BOUNDS,200,200,evidence=True)["classification_sha256"])

    def test_range_guard(self):
        for low, high in ((0,2),(2,1),(1,1400001)):
            grid(BOUNDS,low,high,error="expected 1 <= first <= last")

    def test_gpu_candidate_cannot_hide_negative(self):
        counter=load(METAL).Comparison()
        counter.record(200,[200,199,-200],"indefinite","singular",([200,200,-200],1,1,0))
        result=counter.summary()
        self.assertEqual(result["compared_count"],1)
        self.assertEqual(result["entrywise_class_mismatches"],1)
        self.assertEqual(result["bin_mismatches_by_coordinate"]["y"],1)
        self.assertEqual(result["entrywise_confusion_exact_then_candidate"]["indefinite"]["singular"],1)
        self.assertEqual(result["sign_examples"][0]["m"],200)

    def test_writer_separates_success_and_failure(self):
        publisher=load(PUBLICATION)
        with TemporaryDirectory() as tmp:
            root=Path(tmp)/"repo"
            runtime=Path(tmp)/"state.json"
            report=Path(tmp)/"published.md"
            def observation():
                return {"mathematical_status":"complete","coverage":{"requested_interval":[1,3],"unresolved_count":0},"mps":{"executed":False}}
            success=observation()
            publisher.finish(success,runtime,root,report)
            self.assertEqual(success["status"],"complete")
            self.assertEqual(json.loads(runtime.read_bytes()),success)
            expected=report.read_bytes()
            self.assertIn(b"publication_unconfirmed",expected)
            failed=observation()
            guard=Path(tmp)/"guard"
            guard.write_text("original")
            report.with_suffix(".md.tmp").symlink_to(guard)
            publisher.finish(failed,runtime,root,report)
            self.assertEqual(failed["status"],"publication_failed")
            self.assertEqual(json.loads(runtime.read_bytes()),failed)
            self.assertEqual(report.read_bytes(),expected)
            self.assertEqual(guard.read_text(),"original")

    def test_tail_strictness(self):
        evidence=grid(BOUNDS,1,1,evidence=True)
        self.assertEqual(evidence["tail"],REFERENCE["tail"])
        error=Fraction(7_000_001,3_920_000_000_000)
        self.assertEqual(error,Fraction(evidence["tail"]["error_at_M"]))
        for deficit in (Fraction(0),Fraction(1,10**18)):
            grid(BOUNDS,1,1,evidence=True,coarse=COARSE|{"gap":triple(error-deficit)},error="tail bounds failed")
            for name,sign in (("x",-1),("x",1),("y",1),("beta",-1),("beta",1)):
                endpoint=sign*(1-Fraction(1,2800000)+deficit)
                grid(BOUNDS|{name:triple(endpoint)},1,1,evidence=True,error="Schur tail strictness failed" if name=="beta" else "tail bounds failed")
        grid(BOUNDS|{"x":[3,3,4],"y":[0,0,1]},1,1,evidence=True,error="independent endpoint PD check failed")


if __name__=="__main__":
    unittest.main(argv=[sys.argv[0]],verbosity=2)
