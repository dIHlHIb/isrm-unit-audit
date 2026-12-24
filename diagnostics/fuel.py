"""Apply ISRM marginals to original evaluation fuel inputs on two distinct nested grids."""
from wrf_fetch import *
from direct import *
def unpack(f):
    e=meta[f.name[:-5]]
    b=inflate(data(f.name))
    assert len(b)==e.file_size and zlib.crc32(b)==e.CRC
    idle()
    return b
def sourcegrid():
    f=next(names('*.shp.part'))
    b=unpack(f)
    p=100;r=[]
    while p<len(b):
        n=2*struct.unpack_from('>I',b,p+4)[0]
        x,y,u,v,parts,points=struct.unpack_from('<4d2i',b,p+12)
        assert parts==1 and n==48+points*16
        # Reject a nonrectangular polygon even if its bounds look plausible.
        xy=struct.unpack_from('<%dd'%(points*2),b,p+56)
        area=0
        for j in range(2,len(xy),2):
            assert xy[j-2]==xy[j] or xy[j-1]==xy[j+1]
            area+=(xy[j-2]-xy[j])*xy[j-1]
        assert abs(area)==(u-x)*(v-y)
        r.append((x,y,u,v))
        p+=n+8
        if len(r)%5000==0:idle()
    assert len(r)==166507
    return np.array(r)
def tiles(box):
    q=(box+[2736000,2088000,2736000,2088000])/1000
    assert np.array_equal(q,q.astype(int))
    i=(q[:,0]//144)*28+q[:,1]//144
    assert np.array_equal(i,((q[:,2]-1)//144)*28+(q[:,3]-1)//144)
    assert np.sum((q[:,2]-q[:,0])*(q[:,3]-q[:,1]))==5328*4032
    return i.astype(int),(q[:,0]%144).astype(int),(q[:,1]%144).astype(int),(q[:,2]-q[:,0]).astype(int)
def link(box,src,exp):
    # Integer 1 km pixels are exact. Horizontal edges are all km multiples.
    ar=tiles(box);br=tiles(src)
    a0,b0=[z[0].argsort() for z in (ar,br)]
    ai,bi=[z[0][o].searchsorted(np.arange(37*28+1)) for z,o in ((ar,a0),(br,b0))]
    assert np.all(box[:,2]-box[:,0]==box[:,3]-box[:,1])
    assert np.all(src[:,2]-src[:,0]==src[:,3]-src[:,1])
    rates=np.column_stack((exp,exp.min(axis=1),exp.max(axis=1)))
    data=np.zeros((len(src),5))
    def make(bank,order,lo,hi):
        a=np.full((144,144),-1,dtype=np.int32)
        for i in order[lo:hi]:
            x,y,l=bank[1][i],bank[2][i],bank[3][i]
            a[x:x+l,y:y+l]=i
        assert a.min()>=0
        return a.ravel()
    for j in range(37*28):
        u=make(ar,a0,ai[j],ai[j+1])
        v=make(br,b0,bi[j],bi[j+1])
        # Only unique overlapping pairs need a coefficient.
        k,n=np.unique(u.astype('int64')*len(src)+v,return_counts=True)
        np.add.at(data,k%len(src),rates[k//len(src)]*n[:,None])
        idle()
    assert np.allclose((rates*(ar[3]**2)[:,None]).sum(axis=0),data.sum(axis=0),rtol=1e-10)
    data/=(br[3]**2)[:,None]
    return data
def setup():
    pop,box,exp=geography()
    ip,ic,pct,mass,centers=transfer(box,444,336,-2736000,-2088000,12000)
    w=np.bincount(ip,pop[ic]*mass,minlength=444*336)
    assert abs(w.sum()-pop.sum())<.01
    alt=np.load(out/'alt.npy')
    src=sourcegrid()
    rates=link(box,src,exp)
    np.savez(out/'link.npz',rates=rates,w=w,alt=alt)
def cases():
    aux=np.load(out/'link.npz');rates=aux['rates'];w=aux['w'];alt=aux['alt']
    rows=[];refcheck=None
    for f in sorted(names('*.ncf.part')):
        case=f.name.split('.')[0]
        b=unpack(f);d,m,v=nc(b)
        assert d==[('ny',336),('nx',444)]
        wrf=(getv(b,v['so4ai_Avg'])+getv(b,v['so4aj_Avg']))/alt
        tar=(wrf*w).sum()/w.sum()
        del b
        emissions=[]
        for lev in ['groundlevel','elevated']:
            path=next(names(case+'.*.'+lev+'.dbf.part'))
            b=unpack(path);info=dbhead(b)
            assert info[0]==len(rates)
            k=col(b,info,'key')
            if refcheck is None:refcheck=k
            assert np.array_equal(k,refcheck)
            so=col(b,info,'sox') if 'sox' in info[3] else np.zeros(len(rates))
            emissions.append(so)
            if lev=='elevated':height=col(b,info,'height')
            del b;idle()
        lo,hi=emissions
        base=(lo*rates[:,0]).sum()
        pre=(base+(hi[:,None]*rates[:,:3]).sum(axis=0))*ton/w.sum()
        lower=(base+np.where(hi>=0,hi*rates[:,3],hi*rates[:,4]).sum())*ton/w.sum()
        upper=(base+np.where(hi>=0,hi*rates[:,4],hi*rates[:,3]).sum())*ton/w.sum()
        assert min(pre)>=lower-1e-12 and max(pre)<=upper+1e-12
        naive=(base+(hi*rates[np.arange(len(hi)),np.digitize(height,[57,379])]).sum())*ton/w.sum()
        cut=2*tar/(1+float(K))
        # Improvement iff x is strictly between zero and the signed tie.
        sign=direction(lower,upper,cut)
        print(case,lo.sum(),hi.sum(),tar,lower,upper,cut,sign,flush=True)
        rows.append([case,lo.sum(),hi.sum(),tar,*pre,naive,lower,upper,lower*float(K),upper*float(K),cut,sign,wrf.min(),wrf.max(),lo.min(),hi.min()])
        with open(out/'fuels.csv','w') as f:
            t=csv.writer(f);t.writerow('case ground_tons elevated_tons reference ground low high height_without_rise min max scaled_min scaled_max break_even sign wrf_min wrf_max ground_min elevated_min'.split());t.writerows(rows)
def direction(lower,upper,cut):
    a,b=sorted((0.,cut))
    if lower==upper==0:return 'no effect'
    if a<lower<=upper<b:return 'improve'
    if upper<a or lower>b:return 'worsen'
    return 'ambiguous'
if __name__=='__main__':
    meta={e.filename.split('/')[-1]:e for e in directory()}
    for suffix in ('.shp','.prj'):
        assert len(set(e.CRC for f,e in meta.items() if f.endswith(suffix) and 'FuelScenarios/' in e.filename))==1
    if not (out/'link.npz').exists():setup()
    cases()
