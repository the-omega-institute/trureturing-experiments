"""Four actual bounded examples; exact rational/hex evidence, no transcendental library."""
from pathlib import Path
from fractions import Fraction as F
from datetime import datetime,timezone
import hashlib,json,sys
BASE=Path(__file__).resolve().parent
sys.path.insert(0,str(BASE))
def require(ok,msg):
    if not ok:raise ValueError(msg)
def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()
module=BASE/"scalar_intervals.py"
require(sha(module)=="057a08dbbd461cce633b804ab9845ec1012fad496c2be251685b20e4f60cbda5","frozen module")
import scalar_intervals as scalar
def ratio(q):return {"num_hex":hex(q.numerator),"den_hex":hex(q.denominator)}
def rounded(q,upper=False,places=12):
    scale=10**places
    n=-((-q.numerator*scale)//q.denominator) if upper else (q.numerator*scale)//q.denominator
    require(F(n,scale)>=q if upper else F(n,scale)<=q,"outward rounding")
    sign="-" if n<0 else "";n=abs(n)
    return sign+str(n//scale)+"."+str(n%scale).zfill(places)
def box(interval):
    return {"lower":ratio(interval.lo),"upper":ratio(interval.hi),"width":ratio(interval.width),"outwardDecimalRational":[rounded(interval.lo),rounded(interval.hi,True)]}
cases=[]
for value in [F(3,2),F(2),F(9,4),F(4)]:
    answer=scalar.evaluate(value,F(1,100),max_stage=6,max_floor=64)
    if answer.converged:require(max(answer.u.width,answer.trace.width)<=F(1,100),"actual width predicate")
    require(answer.u.lo<=answer.u.hi and answer.trace.lo<=answer.trace.hi,"ordered intervals")
    cases.append({"X":str(value),"epsilon":"1/100","maxStage":6,"maxFloor":64,"stage":answer.stage,"converged":answer.converged,"status":"converged" if answer.converged else "stage_limit","U":box(answer.u),"trace":box(answer.trace),"correction":box(answer.correction),"sqrt":box(answer.sqrt),"primePowerWeights":[{"n":n,"prime":p,"weight":ratio(w)} for n,p,w in scalar.prime_power_weights(value)]})
require(sha(module)=="057a08dbbd461cce633b804ab9845ec1012fad496c2be251685b20e4f60cbda5","module unchanged during run")
out={"schema":"omega.catalogue-free-value.four-executed-witnesses.v1","utc":datetime.now(timezone.utc).isoformat(),"moduleSHA256":sha(module),"writerSHA256":sha(Path(__file__)),"pythonFlags":{"isolated":sys.flags.isolated,"optimize":sys.flags.optimize},"algorithmInstancesRun":len(cases),"cases":cases,"scope":"Executable exact-rational numerical evidence under captured source and reviewed real-analysis PAPER contracts. Direct U needs no RH; complete critical-line trace identification uses standing RH. Not a native analytic certificate, kernel replay, zero catalogue or state preparation.","nativeCliCountContribution":0,"newFlintOperation":False}
with (BASE/"witnesses.json").open("x",encoding="utf-8") as f:json.dump(out,f,indent=2);f.write("\n")
print(json.dumps({"path":str(BASE/"witnesses.json"),"sha256":sha(BASE/"witnesses.json"),"bytes":(BASE/"witnesses.json").stat().st_size,"instances":len(cases),"cases":[{"X":c["X"],"stage":c["stage"],"status":c["status"],"U":c["U"]["outwardDecimalRational"],"trace":c["trace"]["outwardDecimalRational"]} for c in cases]}))
