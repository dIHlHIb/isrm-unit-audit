"""Direct comparison of the archived differences on the complete native grid."""
from common import *
import numpy as np, gzip,struct,io,csv
def nc(b):
    f=io.BytesIO(b)
    magic=f.read(4);assert magic in (b'CDF\x01',b'CDF\x02')
    def read(k=4):return int.from_bytes(f.read(k),'big')
    def string():
        n=read();return f.read((n+3)//4*4)[:n].decode('latin1')
    def group(t):
        tag,n=read(),read();assert tag==t or tag==n==0
        return range(n)
    def attrs():
        d={}
        for i in group(12):
            name=string(); t=read(); n=read();dt=np.dtype(['','i1','S1','>i2','>i4','>f4','>f8'][t])
            z=f.read((n*dt.itemsize+3)//4*4)
            d[name]=z[:n].decode('latin1').strip() if t==2 else np.frombuffer(z,dt,n).tolist()
        return d
    nrecords=read()
    dims=[(string(),read()) for _ in group(10)]
    meta=attrs()
    info={}
    for _ in group(11):
        name=string();shape=tuple(dims[read()][1] or nrecords for j in range(read()))
        a=attrs();t=read();size=read();start=read(4 if magic[-1]==1 else 8)
        info[name]=(start,shape,t,a)
    return dims,meta,info
def getv(b,v,n=None):
    off,shape,t,attr=v
    assert t in (5,6)
    return np.frombuffer(b,'>f4' if t==5 else '>f8',n or int(np.prod(shape)),off).astype(float)
def readfile(f):
    if f.suffix=='.gz':return gzip.open(f).read()
    return f.read_bytes()
def dbhead(b):
    n,start,stride=struct.unpack_from('<IHH',b,4)
    i=1;cols={}
    for a in range(32,start-1,32):
        name=b[a:a+11].split(b'\0')[0].decode().lower()
        cols[name]=(i,b[a+16]);i+=b[a+16]
    assert stride==i
    return n,start,stride,cols
def col(b,desc,key):
    n,start,stride,cols=desc;i,w=cols[key]
    return np.ndarray((n,),dtype='S%d'%w,buffer=b,offset=start+i,strides=(stride,)).astype(float)
def boxes(b):
    assert struct.unpack_from('<I',b,32)[0]==5 and (len(b)-100)%136==0
    return np.ndarray(((len(b)-100)//136,4),dtype='<f8',buffer=b,offset=112,strides=(136,8))
def order(b,nx=396,ny=246,x0=-2412000,y0=-1620000):
    a=boxes(b)
    assert np.allclose(a[:,2:]-a[:,:2],12000)
    xy=(a[:,:2]-[x0,y0])/12000
    assert abs(xy-xy.round()).max()<1e-5
    ix,iy=xy.round().astype(int).T
    ix=iy*nx+ix
    p=ix.argsort()
    assert np.array_equal(ix[p],np.arange(nx*ny))
    return p
bench=D/'bench'
def archived(pattern):
    fn=next(bench.glob(pattern+'.dbf.gz'))
    p=order(readfile(fn.with_name(fn.name.replace('dbf','shp'))))
    b=readfile(fn);q=dbhead(b);assert len(p)==q[0]
    vals={}
    for k in ('totalpop','pso4','pno3','pnh4','soa','primpm25'):
        vals[k]=col(b,q,k)[p];idle()
    return np.array([vals['totalpop'],vals['pso4'],sum(v for k,v in vals.items() if k!='totalpop')])
def ctm(pattern,show=False):
    fn=next(bench.glob(pattern));b=readfile(fn)
    d,m,v=nc(b)
    if show:print(fn,d,{k:m.get(k) for k in ('XORIG','YORIG','XCELL','YCELL','P_ALP','P_BET','P_GAM','YCENT')},list(v),{k:v[k][3] for k in v if 'SO4' in k or k=='PM25'})
    return b,v
pairs=[
('CAMx','inmapout_2025ef_11*','inmapout_2025ef_ghg*','2025ef_v*','2025ef_ghg*','PM25_SO4'),
('CMAQ','inmapout_2030rg_ref*','inmapout_2030rg_ctl*','cmaq*ref*','cmaq*ctl*','ASO4IJ')]
def evaluate():
    rows=[]
    for name,a,b,c,d,s in pairs:
        i,j=archived(a),archived(b);assert np.array_equal(i[0],j[0])
        w=i[0];assert w.min()>=0
        u,vm=ctm(c);t,vt=ctm(d)
        delta=i[1]-j[1]
        for species,v in [('sulfate',s),('total','PM25_TOT' if name=='CAMx' else 'PMIJ')]:
            if v not in vm or v not in vt:continue
            x,y=getv(u,vm[v]),getv(t,vt[v]);assert len(x)==len(y)==len(w)
            ref=x-y
            base=delta if species=='sulfate' else i[2]-j[2]
            change=base+(float(K)-1)*delta
            assert np.isfinite(ref+change).all() and abs(ref).max()<1000
            if species=='sulfate':np.save(out/(name+'.npy'),np.array([ref,delta,w]))
            for kind,g in [('population',w),('area',np.ones_like(w))]:
                avg=lambda z:np.sum(z*g)/g.sum()
                aa,bb=abs(base-ref),abs(change-ref)
                fit=1+avg(delta*(ref-base))/avg(delta**2)
                rows.append([name,species,kind,g.sum(),avg(ref),avg(base),avg(change),abs(avg(base-ref)),abs(avg(change-ref)),avg(aa),avg(bb),avg(bb<aa),avg(bb>aa),np.sqrt(avg(aa**2)),np.sqrt(avg(bb**2)),fit])
                print(rows[-1],flush=True)
                idle()
    with open(out/'archived.csv','w') as f:
        t=csv.writer(f);t.writerow('model species weighting sum_weight reference old adjusted abs_bias_old abs_bias_adjusted mae_old mae_adjusted improved_share worsened_share rmse_old rmse_adjusted k_leastsquares_in_sample'.split());t.writerows(rows)
if __name__=='__main__':evaluate()
