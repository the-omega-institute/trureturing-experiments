"""Frozen behavioral contracts for the reviewed scalar-value specification."""
from pathlib import Path
from fractions import Fraction as F
import importlib,json,sys,unittest
sys.path.insert(0,str(Path(__file__).resolve().parent))
REFERENCE=json.loads((Path(__file__).with_name("reference.json")).read_bytes())

class ScalarContract(unittest.TestCase):
    def program(self):
        try:
            return importlib.import_module("scalar_intervals")
        except ModuleNotFoundError as error:
            if error.name=="scalar_intervals":
                self.fail("scalar_intervals is not implemented yet")
            raise

    def test_positive_negative_and_crossing_quotient(self):
        m=self.program()
        for lo,hi,expected in [(2,4,(1,4)),(-4,-2,(-4,-1)),(-3,5,(-3,5))]:
            with self.subTest(lo=lo,hi=hi):
                got=m.Interval(F(lo),F(hi)).divide_positive(m.Interval(F(1),F(2)))
                self.assertEqual((got.lo,got.hi),tuple(map(F,expected)))
        with self.assertRaises(ValueError):
            m.Interval(F(-1),F(1)).divide_positive(m.Interval(F(0),F(2)))

    def test_log_one_and_negative_dyadic_exponent(self):
        m=self.program()
        one=m.log_bounds(F(1),8)
        self.assertEqual((one.lo,one.hi),(F(0),F(0)))
        two=m.log_bounds(F(2),8)
        quarter=m.log_bounds(F(1,4),8)
        self.assertEqual((quarter.lo,quarter.hi),(-2*two.hi,-2*two.lo))
        low,high=map(F,REFERENCE["log2"])
        self.assertLessEqual(two.lo,low)
        self.assertGreaterEqual(two.hi,high)
        self.assertLessEqual(quarter.lo,-2*high)
        self.assertGreaterEqual(quarter.hi,-2*low)

    def test_variable_pi_bracket_is_the_paper_sequence(self):
        m=self.program()
        first=m.pi_bounds(1);second=m.pi_bounds(2)
        self.assertEqual((first.lo,first.hi),(F(8,3),F(52,15)))
        self.assertEqual((second.lo,second.hi),(F(304,105),F(1052,315)))
        self.assertLess(second.width,first.width)
        pl,ph=map(F,REFERENCE["pi"])
        self.assertLessEqual(second.lo,pl)
        self.assertGreaterEqual(second.hi,ph)

    def test_square_and_nonsquare_sqrt_grid(self):
        m=self.program()
        square=m.sqrt_bounds(F(9,4),4)
        self.assertEqual((square.lo,square.hi),(F(3,2),F(7,4)))
        nonsquare=m.sqrt_bounds(F(2),4)
        self.assertEqual((nonsquare.lo,nonsquare.hi),(F(5,4),F(3,2)))
        self.assertLessEqual(nonsquare.lo**2,2)
        self.assertGreater(nonsquare.hi**2,2)

    def test_prime_power_floor_and_zero_integer_weight(self):
        m=self.program()
        self.assertEqual(m.prime_power_weights(F(3,2)),[])
        self.assertEqual(m.prime_power_weights(F(9,4)),[(2,2,F(1,8))])
        got=m.prime_power_weights(F(8))
        expected=[(2,2,F(3)),(3,3,F(5,3)),(4,2,F(1)),
                  (5,5,F(3,5)),(7,7,F(1,7)),(8,2,F(0))]
        self.assertEqual(got,expected)
        self.assertNotIn(6,[n for n,p,w in got])

    def test_complete_u2_and_trace_contain_independent_arithmetic_reference(self):
        m=self.program()
        result=m.evaluate(F(2),F(1,100),max_stage=6,max_floor=64)
        self.assertTrue(result.converged)
        self.assertGreaterEqual(result.stage,1)
        self.assertLessEqual(result.stage,6)
        self.assertLessEqual(result.u.width,F(1,100))
        self.assertLessEqual(result.trace.width,F(1,100))
        ul,uh=map(F,REFERENCE["arithmeticU2"])
        cl,ch=map(F,REFERENCE["completeCorrectionU2"])
        sl,sh=map(F,REFERENCE["sqrt2"])
        self.assertLessEqual(result.u.lo,ul)
        self.assertGreaterEqual(result.u.hi,uh)
        corners=[v/s for v in (ul-ch,uh-cl) for s in (sl,sh)]
        self.assertLessEqual(result.trace.lo,min(corners))
        self.assertGreaterEqual(result.trace.hi,max(corners))
        self.assertLessEqual(result.correction.lo,cl)
        self.assertGreaterEqual(result.correction.hi,ch)

    def test_stage_limit_returns_sound_unconverged_interval(self):
        m=self.program()
        result=m.evaluate(F(2),F(1,10**30),max_stage=1,max_floor=64)
        self.assertFalse(result.converged)
        self.assertEqual(result.stage,1)
        self.assertGreater(max(result.u.width,result.trace.width),F(1,10**30))
        ul,uh=map(F,REFERENCE["arithmeticU2"])
        self.assertLessEqual(result.u.lo,ul)
        self.assertGreaterEqual(result.u.hi,uh)

    def test_invalid_domain_precision_and_floor_limit(self):
        m=self.program()
        for x,eps,stages,floor in [(F(1),F(1,10),2,64),(F(2),F(0),2,64),
                                   (F(2),F(1,10),0,64),(F(65),F(1,10),2,64)]:
            with self.subTest(x=x,eps=eps,stages=stages,floor=floor):
                with self.assertRaises(ValueError):
                    m.evaluate(x,eps,max_stage=stages,max_floor=floor)
        with self.assertRaises(ValueError):
            m.Interval(F(2),F(1))

if __name__=="__main__":
    unittest.main(verbosity=2)
