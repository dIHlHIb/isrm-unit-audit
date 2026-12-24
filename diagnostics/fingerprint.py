"""Budget comparisons and same-repository controlled checks."""
from reference import *
import re,hashlib
def compare():
    z=list(csv.DictReader(open(out/'integrals.csv')))
    a=list(csv.DictReader(open(out/'budget.csv')))
    assert len(a)==9
    results=[]
    for h in range(3):
        for metric,key in [('burden','burden_ug'),('dry','dry_ug_per_s')]:
            def obs(sp):
                return sum(float(r[key]) for r in z if r['pollutant']==sp and int(r['level_index'])==h)
            def calc(sp):
                return float(a[sp*3+h][metric])
            ctl=calc(1)/obs('PrimaryPM25')
            m=calc(2)*float(B/G)
            ratio=m/obs('pSO4')
            q=ratio/ctl
            results.append([h,metric,obs('PrimaryPM25'),calc(1),ctl,obs('pSO4'),m/float(K),m,ratio,q,q/float(K),.75<=ctl<=1.33 and abs(q/float(K)-1)<=.25,.75<=ctl<=1.33 and abs(q-1)<=.25])
            print(results[-1])
    with open(out/'fingerprint.csv','w') as f:
        t=csv.writer(f);t.writerow('level endpoint primary_obs primary_calc control sulfate_obs old_calc mass_calc raw normalized normalized_over_K historical modern'.split());t.writerows(results)
    for sp in ['PrimaryPM25','pSO4']:
        vals=[x for x in z if x['pollutant']==sp and float(x['table_exposure'])>0]
        print(sp,len(vals),'maximum fractional differences',*[max(abs(float(x[k])/float(x['table_'+k])-1) for x in vals) for k in ('exposure','mortality')])

if __name__=="__main__":compare()
