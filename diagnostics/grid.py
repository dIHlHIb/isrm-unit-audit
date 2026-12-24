"""Construct 48-km conservative column inputs on the nonzero part of the ISRM domain."""
from archive import fields, np, csv, idle, out, N
def main():
    name='Dz UAvg VAvg WAvg UDeviation VDeviation Kxxyy Kzz M2u M2d SO2oxidation ParticleWetDep SO2WetDep ParticleDryDep SO2DryDep'.split()
    g=dict(fields('W S Layer Dx Dz'.split()))
    x=((g['W']+2736000)//48000).astype(int)
    y=((g['S']+2088000)//48000).astype(int)
    h=g['Layer'].astype(int)
    box=(x*84+y)*27+h
    print('x y h',x.min(),x.max(),y.min(),y.max(),np.bincount(h))
    weight=(g['Dx']/48000)**2
    tot=np.bincount(box,weight)
    assert max(abs(tot-1))<1e-8
    size=108*84*27
    vol=weight*g['Dz']
    depth=np.bincount(box,vol)
    assert np.all(g['Dx']==g['Dx'].astype(int))
    with open(out/'grid.bin','wb') as f:
        for k in name:
            v=g[k] if k in g else next(fields([k]))[1]
            if k in ('UAvg','VAvg','UDeviation','VDeviation','ParticleWetDep','SO2WetDep','SO2oxidation','M2u','M2d'):
                w=np.bincount(box,vol*v)/depth
            else:w=np.bincount(box,weight*v)
            print(k,w[:size].min(),w[:size].max(),np.mean(w[:size]),np.sum(w[size:]))
            w[:size].tofile(f)
            idle()
    s=np.zeros(size//27)
    for r in csv.DictReader(open(out/'integrals.csv')):
        if r['pollutant']=='PrimaryPM25' and int(r['level_index'])==0:
            t=int(r['row_zero'])
            if box[t]>=size:
                assert float(r['burden_ug'])==0
            else:s[box[t]//27]+=1
    print('positive sources',s.sum())
    s.tofile(out/'forcing.bin')
if __name__=='__main__':main()
