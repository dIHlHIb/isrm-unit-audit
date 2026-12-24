"""Optional checks using original public files. See SOURCES.md for terms and input groups."""
import argparse
import csv
import html
import io
import json
import math
import os
import re
import struct
import zipfile
import zlib
from decimal import Decimal
from fractions import Fraction
from pathlib import Path

for key in ("OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[key] = "1"

import numpy as np
from pypdf import PdfReader
import check_isrm as detector
from download import ROOT, FILES, read
from reproduce import K, evaluate, summarize, check


def attachment(blob, key):
    with zipfile.ZipFile(io.BytesIO(blob)) as z:
        return z.read(key)


def traffic(blob):
    """For each county compute six contributions, including separate refuelling."""
    def source(i):
        data = attachment(blob, f"pnas.2107402118.sd0{i}.csv")
        for row in csv.DictReader(io.StringIO(data.decode("latin1"))):
            if row.get("NEI_Data_Year", "2017") == "2017":
                yield row["FIPS_STCOU"], row
    pollutants = ("PM25", "SO2", "NOX", "NH3", "VOC")
    key = "_2017Mortality_2017PM_Deaths_GEMM"
    rates = {c: [Decimal(r[p+key]) for p in pollutants] for c,r in source(1)}
    fuel = dict(source(4))
    check(len(rates) == 3108 and rates.keys() == fuel.keys(), "county coverage")
    mass = {c: [Decimal(0)]*5 for c in rates}
    miles = dict.fromkeys(rates, Decimal(0))
    types = {c: set() for c in rates}
    for c, r in source(3):
        mode = r["Vehicle_Type_VTYPE"]
        check(mode not in types[c], "unexpected duplicate")
        types[c].add(mode)
        distance = Decimal(r["VMT"])
        miles[c] += distance
        for i,p in enumerate(pollutants):
            mass[c][i] += distance * Decimal(r[p+"_EF_grams_per_mile"])
    check(all(len(t) == 13 for t in types.values()), "vehicle coverage")
    for c in sorted(rates):
        terms = [a*b/10**6 for a,b in zip(rates[c],mass[c])]
        terms.append(rates[c][-1]*miles[c]*Decimal(fuel[c]["VOC_EF_grams_per_mile"])/10**6)
        yield [format(v, ".14g") for v in terms]


def model(get):
    for name, spec in FILES.items():
        if spec["group"] != "model":
            continue
        src = get(name).decode()
        assignments = dict(re.findall(r"(?m)^\s*(mwSO2|mwS|mwSO4|SOxToS|StoSO4)\s*=\s*([^/\n]*(?:/[^/\n]+)?)", src))
        def ratio(label):
            a,b = assignments[label].strip().split("/")
            return Fraction(assignments[a.strip()].strip()) / Fraction(assignments[b.strip()].strip())
        old = not name.startswith("v1.8.0/")
        intermediate = Fraction("64.0644") * ratio("SOxToS")
        product = intermediate * ratio("StoSO4")
        check((intermediate == Fraction("32.0655")) != old, name)
        check(Fraction("96.0632") / product == (K if old else 1), name)


def unframe(b):
    check(b[:4] == b"PK\x03\x04", "ZIP local header")
    a,d = struct.unpack_from("<HH", b, 26)
    return (b[30:30+a].decode(), b[30+a+d:])


def matrix(get):
    db = json.loads(detector.DB.read_bytes())
    def block(species, layer, j):
        key = f"{species}_{layer}.{j}.0"
        name = "probe/"+key if species == "PrimaryPM25" and j in detector.SITES else "chunks/"+key
        filename, content = unframe(get(name))
        check(filename == f"{species}/{layer}.{j}.0", filename)
        size, = struct.unpack_from("<I", content, 12)
        return detector.unpack(content[:size])
    def scalar(field):
        key, data = unframe(get(field+".bin"))
        check(key == field+"/0", "unexpected grid")
        return np.frombuffer(detector.unpack(data, 596444*8, 8), "<f8")[:detector.N]
    def current():
        for s in detector.SP:
            for h in range(3):
                for j in detector.SITES:
                    yield f"{s}/{h}/{j}", block(s,h,j)[:min(5,detector.N-5*j)*detector.N*4]
    def history():
        for h in range(3):
            for s in detector.SP:
                b = get(f"probe/{s}L{h}.slice")
                name, data = unframe(b)
                check(name == f"{s}L{h}.nc", name)
                if b[8] == 8:
                    data = zlib.decompressobj(-15).decompress(data, 8_000_000)
                yield from detector.classic(io.BytesIO(data),h,s)
    check(detector.classify(current(), db) == "legacy-match", "current probes")
    check(detector.classify(history(), db, True) == "legacy-match", "historical probes")
    for name in ["original.zip","m.zip"]:
        with zipfile.ZipFile(io.BytesIO(get(name))) as z:
            key = next(s for s in z.namelist() if s.endswith(".csv"))
            with z.open(key) as fp:
                check(detector.compare_table(detector.table(fp),db) == "legacy-match", name)
            if name == "m.zip":
                with z.open(key) as fp:
                    keys = fp.readline().decode().strip().split(",")
                    table = dict(zip(keys,np.loadtxt((s for s in fp if s[:1].isdigit()),delimiter=",").T))
    pop, death = scalar("TotalPop"), scalar("MortalityRate")
    check(np.allclose(pop,table["Population"]), "population order")
    counts, errors = 0, []
    for h,layer in enumerate(detector.HEIGHTS):
        for j in detector.SITES:
            a = np.frombuffer(block("pSO4",h,j),"<f4").reshape(5,-1)
            for i,r in enumerate(a):
                idx = 5*j+i
                if idx >= detector.N:
                    continue
                y = table["Con_pop_SO2_"+layer][idx]
                x = (r@pop)*1e12/31556952
                if y:
                    errors.append(abs(x/y-1))
                else:
                    check(x == 0, "expected zero")
                counts += 1
    check(counts == 93 and len(errors) == 90 and max(errors)<.000022,"raw to marginal check")
    print("93 sulfate rows, 3 zeros. Maximum positive relative error",max(errors))
    return block,table,pop*death/100000


def cell(table, lat, lon):
    a,b,o,c = np.radians([33.,45.,40.,-97.])
    f = lambda t: math.tan(math.pi/4+t/2)
    n = math.log(math.cos(a)/math.cos(b))/math.log(f(b)/f(a))
    scale = 6370997*math.cos(a)*f(a)**n/n
    rho = scale/f(math.radians(lat))**n
    theta = n*(math.radians(lon)-c)
    x,y = rho*math.sin(theta),scale/f(o)**n-rho*math.cos(theta)
    x0,x1,y0,y1 = [table["Location_"+k] for k in "WESN"]
    i, = np.flatnonzero((x0<=x)&(x<x1)&(y0<=y)&(y<y1))
    return int(i)


def ethanol(blob, matrix_data):
    block,table,weights = matrix_data
    weights = weights * 1.0465819687408728 * 1.025229357798165
    pages = [p.extract_text() for p in PdfReader(io.BytesIO(blob)).pages[30:34]]
    groups = ["Corn Stover", "Feedstock", "Direct Facility", "Local Manure", "Local Landfill"]
    cases = []
    for line in pages[2].splitlines():
        if line.startswith("Corn Stover"):
            a = np.zeros((5,5))
        for i,group in enumerate(groups):
            if line.startswith(group):
                a[i,:] = list(map(float,line.split()[-5:]))
        if line.startswith("Total Local"):
            cases.append(a)
    published = [line.split()[:3] for line in pages[3].splitlines() if re.match(r"^(1|2|3A|3B|4|5) ",line)]
    check(len(cases)==6 and len(published)==12, "unexpected layout")
    species = ("pNO3","pSO4","SOA","pNH4","PrimaryPM25")
    def responses(i):
        j,r = divmod(i,5)
        return np.array([np.frombuffer(block(s,0,j),"<f4").reshape(5,-1)[r] for s in species],float)
    vectors = {}
    errors = []
    for state,page in enumerate(pages[:2]):
        sites = re.findall(r"(\d{2}\.\d{3})\s+(-\d{2,3}\.\d{3})",page)
        check(len(sites)==5,"coordinate layout")
        ids = [cell(table,float(lat),float(lon)) for lat,lon in sites]
        for i in ids:
            if i not in vectors:
                vectors[i] = responses(i)
        for j,a in enumerate(cases):
            name, rr1, rr2 = published[6*state+j]
            x = sum(vectors[i]*v[:,None] for i,v in zip(ids,a))*1e9/31556952
            sulfur = x[1]
            other = x.sum(axis=0)-sulfur
            m = summarize(weights,other,sulfur)
            for rr, ref in [(1.06,rr1),(1.14,rr2)]:
                for k in [1,float(K)]:
                    raw = float(np.expm1(math.log(rr)/10*(other+k*sulfur))@weights)
                    check(abs(raw-evaluate(m,rr,k))<1e-18,"moment check")
                    if k==1:
                        errors.append(abs(raw/float(ref)-1))
            yield [["IA","CA"][state],name,*m]
    check(len(vectors)==6 and max(errors)<.00601, "baseline mismatch")
    print("Maximum baseline relative discrepancies", max(errors[::2]),max(errors[1::2]))


def displayed(get):
    # Figure 2: red plateau on the sulfur panel and blue price line.
    pdf = PdfReader(io.BytesIO(get("uses/good25.pdf")))
    text = " ".join(pdf.pages[11].extract_text().split())
    check(all(s in text for s in ["$27,500","$52,100","$13,650"]), "prices")
    shares = " ".join(pdf.pages[14].extract_text().split())
    check(all(s in shares for s in ["51%","54%","56%"]), "shares")
    image = pdf.pages[11]["/Resources"]["/XObject"]["/Im0"]
    rgb = np.frombuffer(image.get_data(),np.uint8).reshape(690,1441,3)[:,600:880]
    def line(channel):
        pixels = (rgb[:,:,channel]>170) & (np.delete(rgb, channel, axis=2).max(2)<90)
        loc = np.flatnonzero(pixels.mean(1)>.95)
        check(4<=len(loc)<=8, "line width")
        return loc.mean()
    check(line(0)==164.5 and abs((617-line(2))*450000/527/27500-1)<.03, "cost plot")
    body = html.unescape(get("tutorial.html").decode())
    check(re.search(r"0\.000005.*?0\.000033.*?0\.000053.*?0\.000062.*?0\.000029.*?0\.000182",body,re.S),
          "tutorial values")
    check(all(s in body for s in ("1.0465819687408728","1.025229357798165")), "demographic factors")
    data = attachment(get("us_sup.zip"),"sciadv.aed7425_sm.pdf")
    text = PdfReader(io.BytesIO(data)).pages[11].extract_text()
    check("Table S2" in text and "exclusively from SO" in text, "species")
    check([s.split()[-2:] for s in text.splitlines() if s.strip().startswith("South ")]
          == [["0.24","0.02"],["10%","10%"]], "South entries")
    data = attachment(get("pmc6500143.zip"),"pnas.1816102116.sapp.pdf")
    pdf = PdfReader(io.BytesIO(data))
    lines = [s.split() for i in [19,20] for s in pdf.pages[i].extract_text(extraction_mode="layout").splitlines()]
    numeric = [v for v in lines if len(v)>=7 and re.fullmatch(r"\d+\.\d\d",v[-1])]
    parts = [v[-6:] for v in numeric]
    check(len(parts)==59 and parts[-1][-3:]==["135.56","168.22","885.58"], "S2 totals")
    for col in zip(*parts):
        check(sum(Decimal(v) if v!="-" else 0 for v in col[:-1])==Decimal(col[-1]), "S2 components")
    for factor in [1,K]:
        def adjusted(row):
            a = [Fraction(v) if v!="-" else 0 for v in row]
            a[5] += a[3]*(factor-1)
            a[3] *= factor
            return a
        sectors = {" ".join(t[:-6]):adjusted(t[-6:]) for t in numeric[:-1]}
        leader = max(sectors,key=lambda k:sectors[k][5])
        pair = max((v[i],key,i) for key,v in sectors.items() for i in range(5))
        total = adjusted(parts[-1])
        check("coal" in leader and len(sectors)==58, "sector leaders")
        check(pair[1:]==(leader,3) and max(total[:5])==total[1], "pair and pollutant leaders")


def compare(name, columns, content, output):
    fp = ROOT / "data" / (name+".csv")
    if output:
        output.mkdir(parents=True, exist_ok=True)
        with (output/fp.name).open("x",newline="") as f:
            w = csv.writer(f,lineterminator="\n")
            w.writerow(columns)
            w.writerows(content)
    with fp.open() as f:
        records = list(csv.reader(f))
    check(records[0]==columns and len(records)==len(content)+1, name)
    for x,y in zip(records[1:],content):
        check(len(x)==len(y),name)
        for a,b in zip(x,y):
            if a!=str(b):
                check(math.isclose(float(a),float(b),rel_tol=1e-10,abs_tol=1e-28),name)


def rebuild(get, output=None):
    from reproduce import MOMENTS
    model(get)
    displayed(get)
    print("Checked both conversions, published numbers and plotted unit cost.")
    compare("traffic",["PM25","SO2","NOX","NH3","VOC","refuel"],list(traffic(get("uses/traffic.zip"))),output)
    data = matrix(get)
    compare("ethanol",["state","case",*MOMENTS],list(ethanol(get("uses/es4c12920_si_001.pdf"),data)),output)
    print("Published-input checks passed.")


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--cache",type=Path,default=ROOT/"inputs")
    p.add_argument("--fetch",action="store_true",help="download missing files using verified public requests")
    p.add_argument("--output",type=Path,help="optionally write regenerated CSVs into a new directory")
    args = p.parse_args()
    rebuild(lambda name: read(name,args.cache,args.fetch),args.output)
    from reproduce import main
    main()
