"""Offline replication of the unit audit. Python 3.11+ standard library."""
import csv
import math
import time
from collections import Counter
from fractions import Fraction as F
from pathlib import Path

import check_isrm as detector

ROOT = Path(__file__).resolve().parent
G, S, A = map(F, ("64.0644", "32.0655", "96.0632"))
K = (A/G)**2
MOMENTS = "wa wb waa wab wbb w_total max_abs".split()


def check(condition, message):
    if not condition:
        raise ValueError(message)


def rows(key):
    with (ROOT / "data" / (key+".csv")).open(encoding="utf8", newline="") as f:
        return list(csv.DictReader(f))


def summarize(w, a, b):
    """Used only during optional rebuilding, with NumPy arrays from original rows."""
    check(min(w)>=0, "negative risk weight")
    peak = max(abs(a)+float(K)*abs(b))
    return [float(v) for v in (w@a,w@b,w@(a*a),w@(a*b),w@(b*b),w.sum(),peak)]


def evaluate(m, rr, k):
    """Two terms of expm1. Test a uniform Taylor remainder for the stated range."""
    a,b,aa,ab,bb,w,peak = m
    beta = math.log(rr)/10
    z = beta*peak
    check(0 <= k <= float(K) and w*math.exp(z)*z**3/6 < 1e-18, "remainder bound")
    return beta*(a+k*b) + beta**2*(aa+2*k*ab+k*k*bb)/2


def classification(lo, hi, t):
    """Piecewise linear absolute-error difference, with both signs allowed."""
    check(lo<=hi, "reversed limits")
    k = float(K)
    points = [lo,hi] + [v for v in [t,t/k] if lo<v<hi]
    diffs = [abs(k*x-t)-abs(x-t) for x in points]
    if max(diffs)<0:
        return "closer"
    if min(diffs)>0:
        return "farther"
    if all(v==0 for v in diffs):
        return "unchanged"
    return "height dependent"


def physical():
    old = G*(G/S)*(S/A)
    check(G*(S/G)==S and G*(S/G)*(A/S)==A, "one mole")
    check(A/old==K==F(57675864964,25651545921), "exact conversion")
    check(float(K)==detector.K, "checker multiplier")
    print(f"One mole of SO2, complete oxidation: {float(old):.5f} vs {float(A)} g sulfate")
    print(f"Historical fraction {1/float(K):.10f}, K = {K} = {float(K):.10f}")
    ratios = []
    for x in rows("balance"):
        p = float(x["primary_model"])/float(x["primary_table"])
        s = float(x["sulfate_model"])/float(x["sulfate_table"])
        check(.75<=p<=1.33 and abs(s/p/float(K)-1)<.25, "physical comparison")
        ratios.append(s/p)
    check(len(ratios)==6, "budget count")
    print(f"Six normalized budget ratios {min(ratios):.3f} to {max(ratios):.3f}")
    coarse = [float(r["log_correlation"]) for r in rows("coarse")]
    check(len(coarse)==12 and max(coarse)<.95, "earlier spatial check")
    print(f"Earlier spatial correlations {min(coarse):.3f} to {max(coarse):.3f} missed 0.95.")
    # Original PNAS 2019 valuation only, Table S2, displayed billion USD.
    total, sulfur = F("885.58"), F("135.56")
    new = total+(K-1)*sulfur
    check(new == total-sulfur+K*sulfur, "component sum")
    print(f"Original 2011 valuation only, billion USD: {float(total)} -> {float(new):.3f}"
          f" ({float(100*(new/total-1)):.2f}%). No new national estimate.")
    # Figure 3 reports a 12% leader and an 11% sulfur component.
    # Allow a full percentage point of error and half a display unit for totals.
    coal_min = F(".10")*(total-F(".005"))
    leader_max = F(".13")*(total+F(".005"))
    other_sulfur_max = sulfur+F(".005")-coal_min
    check(K*coal_min > leader_max and coal_min>other_sulfur_max, "Figure 3 bounds")
    print("Figure 3 grouping only: elevated coal SO2 overtakes ground agriculture NH3.")


def benchmarks():
    counts = Counter()
    seen = set()
    for r in rows("comparisons"):
        check(r["case"] not in seen, "duplicate scenario")
        seen.add(r["case"])
        lo,hi,t = [float(r[k]) for k in ("low","high","target")]
        result = classification(lo,hi,t)
        if r["model"]=="WRF-Chem":
            counts[result] += 1
        else:
            check(result=="farther",r["model"])
        print(f'{r["case"]:12} {t: .7f}   [{lo: .7f}, {hi: .7f}]  '
              f'[{lo*float(K): .7f}, {hi*float(K): .7f}]   {result}')
    check({"power","road"} <= seen and len(seen)==14, "missing comparisons")
    check(counts==Counter({"farther":8,"closer":1,"height dependent":2,"unchanged":1}),"fuel counts")


def applications():
    county = rows("traffic")
    check(len(county)==3108, "county count")
    amounts = {p:math.fsum(float(x[p]) for x in county) for p in county[0]}
    old = math.fsum(amounts.values())
    new = old+(float(K)-1)*amounts["SO2"]
    check(round(old,-2)==19800 and round(new,2)==20015.89, "traffic")
    print(f"Traffic 2017, fixed marginal weights: {old:.2f} -> {new:.2f} "
          f"({100*(new/old-1):.3f}%). SO2 term {amounts['SO2']:.2f} -> {float(K)*amounts['SO2']:.2f}")

    # Official tutorial, first printed row. Inputs rounded to 1e-6 micrograms/m3.
    total = sum(F(v,10**6) for v in (5,33,53,62,29))
    revised = total + (K-1)*F(62,10**6)
    print(f"Tutorial PM, ug/m3: {float(total):.6f} -> {float(revised):.9f} (+/- {float(K)/2e6:.3g})")

    # 2025 point-source study, Figure 2. Independent readings of the vertical axis.
    y = 164.5
    cost = (617-y)*450000/(617-90)
    cost2 = 75000+(529.5-y)*300000/(529.5-178.5)
    lower = cost-max(.05*cost,8*450000/525)
    check(abs(cost-cost2)<.01*cost and 27500<52100<27500*K<lower,"control ranking")
    print(f"Point source SO2 benefit, 2017 USD per study ton: 27500 -> {float(27500*K):.2f}. "
          f"Primary 52100. Conservative plotted cost {lower:.0f} or more.")
    remaining = F(".56")*(1+F(".54")*(K-1))/(1+F(".51")*(K-1))
    print(f"Fixed choices, remaining fraction: 56% -> {100*float(remaining):.2f}%")

    # Biorefinery S20, two risks, no change in the other four components.
    for state in ["IA","CA"]:
        for rr in [1.06,1.14]:
            pairs = {}
            for x in rows("ethanol"):
                if x["state"]!=state:
                    continue
                m = [float(x[q]) for q in MOMENTS]
                pairs[x["case"]] = [9e6*evaluate(m,rr,k) for k in [1,float(K)]]
            order = lambda i: sorted(pairs,key=lambda c:pairs[c][i])
            check(len(pairs)==6 and order(0)==order(1), "scenario order")
            gap = [x-y for x,y in zip(pairs["2"],pairs["3A"])]
            check(0<gap[1]<gap[0], "case gap")
            print(f"{state} RR {rr} USD/1000 MJ, case 1: {pairs['1'][0]:.5f} -> {pairs['1'][1]:.5f}. "
                  f"Case 2 minus 3A: {gap[0]:.5f} -> {gap[1]:.5f}.")

    # 2026 coal-only study, South, Table S2.
    for year,value in [(2002,F(".24")),(2019,F(".02"))]:
        check((value*K)/(10*value*K)==F(".10"), "relative disparity")
        print(f"South {year}, absolute disparity ug/m3: {float(value):.2f} -> {float(K*value):.3f}. "
              "Reported 10% relative disparity unchanged.")


def main():
    start = time.monotonic()
    physical()
    print("\nComparison      target          historical               scaled          agreement")
    benchmarks()
    print("\nFour papers and one tutorial. Conditional arithmetic only.")
    applications()
    from tests import run_tests
    run_tests()
    print(f"Offline checks passed in {time.monotonic()-start:.2f} seconds.")


if __name__ == "__main__":
    main()
