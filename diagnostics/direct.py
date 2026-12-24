"""Out-of-sample application of the RELEASED population table to EPA emissions."""
from reference import *
from collections import defaultdict
import re
scale=6370997/6370000
ton=.90718474
def geography():
    import zipfile
    z=zipfile.ZipFile(D/'m.zip')
    headers=z.open(z.namelist()[-1]).readline().decode().strip().split(',')
    ids=[headers.index(k) for k in ['Population','Location_W','Location_S','Location_E','Location_N']+['Con_pop_SO2_'+h for h in layers]]
    vals=np.loadtxt(z.open(z.namelist()[-1]),delimiter=',',skiprows=1,usecols=ids)
    assert vals.shape==(52411,8)
    idle()
    return vals[:,0],vals[:,1:5],vals[:,5:]
def transfer(box,nx,ny,x0,y0,step):
    # Pairs intersecting regular pixels. Return pixel index, native index,
    # area fraction of regular and of native cell, and nearest-pixel test.
    l,b,r,t=((box-[x0,y0,x0,y0])/step).T
    x=l.astype(float);ix=np.floor(x).astype(int);iy=np.floor(b).astype(int)
    f=[];g=[];v=[]
    for i in range(1+int(np.ceil((r-l).max()))):
        for j in range(1+int(np.ceil((t-b).max()))):
            p,q=ix+i,iy+j
            w=np.minimum(r,p+1)-np.maximum(l,p)
            h=np.minimum(t,q+1)-np.maximum(b,q)
            m=(w>0)&(h>0)&(p>=0)&(q>=0)&(p<nx)&(q<ny)
            f.append((p[m]+nx*q[m]));g.append(np.where(m)[0]);v.append((w*h)[m]);idle()
    ip=np.concatenate(f);ic=np.concatenate(g);ratio=np.concatenate(v)
    px=np.floor((l+r)/2).astype(int);py=np.floor((b+t)/2).astype(int)
    centers=np.where((px>=0)&(px<nx)&(py>=0)&(py<ny),px+nx*py,-1)
    areas=(r-l)*(t-b)
    return ip,ic,ratio,ratio/areas[ic],centers
def stacks():
    # Exact grouping by geometry and four reported release attributes.
    d=defaultdict(float)
    for prefix,sgn in [('2025ef',1),('2025ef_ghg-1S',-1)]:
        p=prefix+'_point_12US2'
        shape=(A/(p+'.shp')).read_bytes()
        total=0
        with gzip.open(A/(p+'.dbf.gz')) as f:
            head=f.read(385)
            n,l,s,c=dbhead(head)
            assert len(shape)==100+28*n and l==385 and c['sox']==(121,24) and c['diam']==(169,24)
            assert struct.unpack_from('<I',shape,32)[0]==1
            for i in range(0,n,4000):
                b=f.read(s*min(n-i,4000))
                for j in range(0,len(b),s):
                    v=float(b[j+121:j+145])
                    if v==0:continue
                    u=112+28*(i+j//s)
                    d[shape[u:u+16]+b[j+169:j+s]]+=v*sgn
                    total+=v
                idle()
        print(p,total)
    return [(struct.unpack_from('<dd',k),float(k[40:64]),s) for k,s in d.items() if s!=0]
def pointcase(box,exp):
    raw=stacks()
    xys=np.array([p for p,h,s in raw])*scale
    values=np.array([s for p,h,s in raw])
    hh=np.array([h for p,h,s in raw])
    # Index by 48-km tiles, then check every rectangle in the same tile.
    bins=defaultdict(list)
    for i,(x,y) in enumerate((box[:,:2]-[-2736000,-2088000])//48000):bins[(x,y)].append(i)
    match=[]
    for x,y in xys:
        ids=bins[((x+2736000)//48000,(y+2088000)//48000)]
        z=box[ids]
        v=np.where((z[:,0]<=x)&(z[:,2]>x)&(z[:,1]<=y)&(z[:,3]>y))[0]
        assert len(v)<=1
        match.append(ids[v[0]] if len(v) else -1)
        if len(match)%500==0:idle()
    match=np.array(match)
    keep=match>=0
    a=exp[match[keep]]*ton*values[keep,None]
    print('stacks, excluded absolute tons, max contribution from exclusions under max rate, +/- tons',len(raw),np.sum(~keep),abs(values[~keep]).sum(),abs(values[~keep]).sum()*exp.max()*ton,values[values>0].sum(),values[values<0].sum())
    return [*a.sum(axis=0),a.min(axis=1).sum(),a.max(axis=1).sum(),a[np.arange(len(a)),np.digitize(hh[keep],[57,379])].sum()],values.sum()
def flatcase(ip,ic,frac,exp):
    p=order((A/'2030rg_ref_anthro_12US2.shp').read_bytes())
    def read(k):
        b=readfile(A/f'2030rg_{k}_anthro_12US2.dbf.gz')
        v=col(b,dbhead(b),'sox')[p];idle()
        print(k,v.sum())
        return v
    v=read('ref')-read('ctl')
    w=np.bincount(ip,frac,minlength=len(v))
    assert abs(w-1).max()<1e-7
    print('area sources, +/- tons',np.count_nonzero(v),v[v>0].sum(),v[v<0].sum())
    result=np.sum(v[ip]*frac*exp[ic,0])*ton
    check=np.sum(np.bincount(ip,exp[ic,0]*frac)*v)*ton
    assert abs(result-check)<1e-8
    return [result],v.sum()
def main():
    pop,box,exp=geography()
    ip,ic,pct,mass,centers=transfer(box,396,246,-2412000*scale,-1620000*scale,12000*scale)
    g=np.bincount(ip,mass*pop[ic],minlength=396*246)
    print('pop, missed fraction',pop.sum(),1-g.sum()/pop.sum())
    lines=[]
    for name in ('CAMx','CMAQ'):
        target,archived,w=np.load(out/(name+'.npy'))
        ref=np.sum(g*target)/pop.sum()
        alt=np.sum(np.append(target,0)[centers]*pop)/pop.sum()
        old=np.sum(g*archived)/pop.sum()
        means,tons=pointcase(box,exp) if name=='CAMx' else flatcase(ip,ic,pct,exp)
        for m,v in zip(['ground','low','high','min','max','stack_without_rise'],means):
            x=v/pop.sum();y=x*float(K)
            lines.append([name,m,tons,ref,alt,old,x,y,abs(x-ref),abs(y-ref),ref/x,2*ref/(float(K)+1)])
            print(lines[-1],flush=True)
        idle()
    with open(out/'direct.csv','w') as f:
        t=csv.writer(f);t.writerow('ctm height delta_short_tons target_area target_center old_archive ISRM ISRM_scaled abs_old abs_scaled match_multiplier break_even_old'.split());t.writerows(lines)
if __name__=='__main__':main()
