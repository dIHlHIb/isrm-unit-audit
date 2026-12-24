"""Optional reconstruction of the paired physical comparisons, one at a time."""
import argparse
import csv
import math
import os
import runpy
import subprocess
import sys
import tempfile
from pathlib import Path
from download import FILES, ROOT, read
from reproduce import rows, check


def verify(which, folder):
    def records(filename):
        with (folder/filename).open() as f:
            return list(csv.DictReader(f))
    def matching(a,b):
        check(math.isclose(float(a),float(b),rel_tol=1e-7,abs_tol=1e-11), f"Mismatch {a}, {b}")
    if which=="budget":
        items = records("fingerprint.csv")
        check(len(items)==6,"budget length")
        for a,b in zip(items,rows("balance")):
            check(a["level"]==b["height"] and a["endpoint"]==b["quantity"],"budget ordering")
            for x,y in zip(["primary_obs","primary_calc","sulfate_obs","mass_calc"],
                           ["primary_table","primary_model","sulfate_table","sulfate_model"]):
                matching(a[x],b[y])
        return
    if which=="epa":
        all_rows = records("direct.csv")
        for ref in rows("comparisons")[:2]:
            m = {r["height"]:r for r in all_rows if r["ctm"]==ref["model"]}
            matching(m["ground"]["target_area"],ref["target"])
            matching(m.get("min",m["ground"])["ISRM"],ref["low"])
            matching(m.get("max",m["ground"])["ISRM"],ref["high"])
    else:
        fuels = {r["case"]:r for r in records("fuels.csv")}
        check(len(fuels)==12,"fuel coverage")
        for ref in rows("comparisons")[2:]:
            for x,y in zip(["reference","min","max"],["target","low","high"]):
                matching(fuels[ref["case"]][x],ref[y])


def main():
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("which",choices=["budget","epa","wrf"])
    p.add_argument("--cache",type=Path,default=ROOT/"inputs")
    p.add_argument("--fetch",action="store_true")
    args=p.parse_args()
    for key in ["OPENBLAS_NUM_THREADS","VECLIB_MAXIMUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS"]:
        os.environ[key]="1"
    for name,spec in FILES.items():
        required = spec["group"]==args.which or name=="m.zip"
        if args.which=="budget":
            required |= name.startswith(("chunks/pSO4_","probe/PrimaryPM25_"))
        if required:
            read(name,args.cache,args.fetch)
    code = ROOT/"diagnostics"
    sys.path.insert(0,str(code))
    os.environ["ISRM_INPUT"]=str(args.cache.resolve())
    with tempfile.TemporaryDirectory(dir=ROOT) as tmp:
        folder = Path(tmp)/"results"
        folder.mkdir()
        os.environ["ISRM_OUTPUT"]=str(folder)
        def run(name):
            runpy.run_path(str(code/(name+".py")),run_name="__main__")
        if args.which=="budget":
            run("archive")
            run("grid")
            exe = Path(tmp)/"budget"
            subprocess.run(["cc","-O2","-std=gnu11",str(code/"budget.c"),"-lm","-o",str(exe)],check=True)
            with (folder/"budget.csv").open("wb") as f:
                subprocess.run([str(exe)],cwd=tmp,stdout=f,check=True)
            run("fingerprint")
        elif args.which=="epa":
            run("reference")
            run("direct")
        else:
            run("air")
            run("fuel")
        verify(args.which,folder)
        print("Rebuilt and verified",args.which)


if __name__=="__main__":
    main()
