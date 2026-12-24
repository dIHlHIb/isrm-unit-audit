"""Small deterministic tests, including a synthetic mixed matrix and a signed case."""
import hashlib
import json
import struct

import check_isrm as c


def run_tests():
    from reproduce import check, classification, evaluate
    import math

    check(classification(-.003845,-.001255,-.008454)=="closer","negative contrast")
    check(classification(.8,.8,1)=="farther","overshoot")
    check(classification(.3,.8,1)=="height dependent","crossing")
    check(classification(0,0,1)=="unchanged","zero")
    # Verify the reduced moments against a direct signed calculation on three receptors.
    w,a,b = [2.,3.,1.], [1e-9,-2e-9,3e-9], [-4e-9,5e-9,0.]
    dot = lambda v: sum(x*y for x,y in zip(w,v))
    m = [dot(a),dot(b),dot(x*x for x in a),dot(x*y for x,y in zip(a,b)),
         dot(y*y for y in b),sum(w),max(abs(x)+c.K*abs(y) for x,y in zip(a,b))]
    for k in [1,c.K]:
        val = sum(v*math.expm1(math.log(1.14)/10*(x+k*y)) for v,x,y in zip(w,a,b))
        check(abs(evaluate(m,1.14,k)-val)<1e-24,"signed weights")
    sig = json.loads(c.DB.read_bytes())
    check(len(sig["raw"])==42,"signature count")
    check(c.compare_table(sig["table"],sig)=="legacy-match","marginal signature")
    check(c.compare_table(dict(sig["table"],SO2=sig["table"]["scaled"]),sig)=="K-scaled-match",
          "scaled marginal signature")
    def digest(x):
        return hashlib.sha256(x).hexdigest()
    db = {"raw":{}}
    old,scaled = {},{}
    for h in range(3):
        for species in c.SP:
            key = f"{species}/{h}/0"
            x = struct.pack("<2f",h+1,0)
            y = struct.pack("<2f",(h+1)*c.K,0) if species=="pSO4" else x
            db["raw"][key] = {"old":digest(x),"scaled64":digest(y)}
            old[key],scaled[key] = x,y
    check(c.classify(old.items(),db)=="legacy-match","old")
    check(c.classify(scaled.items(),db)=="K-scaled-match","scaled")
    first = "pSO4/0/0"
    uniform = {k:struct.pack("<2f",(int(k.split("/")[1])+1)*c.K,0) for k in old}
    for sample in [dict(old,**{first:scaled[first]}),dict(old,**{first:struct.pack("<2f",1.000001,0)}),
                   dict(old,**{first:struct.pack("<2f",1,1)}),uniform,
                   {k:v for k,v in old.items() if k!=first}]:
        try:
            c.classify(sample.items(),db)
        except ValueError:
            continue
        raise ValueError("checker accepted incomplete or altered sample")


if __name__=="__main__":
    run_tests()
    print("Tests passed.")
