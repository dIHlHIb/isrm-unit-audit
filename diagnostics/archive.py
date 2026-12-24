"""Read and integrate Zarr surface mass, using the distributed cell geometry."""
from common import *
import struct, zlib, csv, zipfile, json, io, compression.zstd
import numpy as np
N=52411
def sections(f):
    with f.open('rb') as fd:
        while (header:=fd.read(30))[:4]==b'PK\x03\x04':
            method=struct.unpack_from('<H',header,8)[0]
            crc,size,_,a,b=struct.unpack_from('<IIIHH',header,14)
            key=fd.read(a).decode()
            fd.read(b)
            dat=fd.read(size)
            if len(dat)!=size: return # trailing partial next local header
            if method==8:dat=zlib.decompress(dat,-15)
            assert zlib.crc32(dat)==crc
            yield key,dat
def decode(d):
    flags,typ,size,bs,stored=struct.unpack_from('<BBIII',d,2)
    assert stored==len(d) and typ in (4,8) and flags&1 and not flags&2
    result=np.empty(size,dtype='u1')
    for i,p in enumerate(range(0,size,bs)):
        k=struct.unpack_from('<I',d,16+i*4)[0]
        length=struct.unpack_from('<I',d,k)[0]
        c=d[k+4:k+4+length]
        m=min(bs,size-p)
        t=c if length==m else compression.zstd.decompress(c)
        result[p:p+m].reshape(-1,typ)[:]=np.frombuffer(t,'u1').reshape(typ,-1).T
    return result.view('<f%d'%typ)
def fields(names):
    for fn in ('22914986','11403544851','5716530429','14384179'):
        for key,d in sections(D/('grid'+fn)):
            if key.endswith('/0') and key[:-2] in names:
                yield key[:-2],decode(d)
                idle()
def rows():
    raw=dict(sections(D/'chunks/layers_0'))
    assert struct.unpack('<3i',raw['layers/0'][16:])==(0,3,6)
    names='Dx W S Volume TotalPop MortalityRate ParticleDryDep Dz'.split()
    area={}
    for k,v in fields(names):area[k]=v[:N].copy()
    x=area['W'];y=area['S'];w=area['Dx']
    z=zipfile.ZipFile(D/'m.zip')
    table=np.loadtxt(z.open(z.namelist()[-1]),skiprows=1,delimiter=',',usecols=(1,2,4,6,*(p+h*5+s for p in (24,39) for h in range(3) for s in (1,3))))
    assert np.all(x==table[:,3]) and np.all(y==table[:,2])
    print('pop and mortality differences',np.max(abs(table[:,0]-area['TotalPop'])),np.max(abs(table[:,1]-area['MortalityRate'])))
    a=w*w;pop=table[:,0];vol=area['Volume']
    assert np.allclose(a*area['Dz'],vol)
    met=np.stack((vol,a*area['ParticleDryDep'],pop*1e12/31556952,pop*table[:,1]*1e7/31556952*np.log(1.06)/10),axis=1)
    err=[];rows=[];em=[]
    for h in range(3):
        for k in chunks:
            for idx,(what,folder) in enumerate([('PrimaryPM25',D/'probe'),('pSO4',D/'chunks')]):
                name=f'{what}/{h}.{k}.0'
                v=decode(dict(sections(folder/name.replace('/','_')))[name]).reshape(5,N)
                for j in range(min(5,N-k*5)):
                    r=k*5+j
                    mass,flux,expo,mm=np.sum(v[j,:,None]*met,axis=0)
                    et,mt=table[r,10+h*2+idx],table[r,4+h*2+idx]
                    if not et:assert np.all(v[j]==0) and mt==0
                    else:err.append([abs(expo/et-1),abs(mm/mt-1)])
                    rows.append([what,h,r,x[r]+w[r]/2,y[r]+w[r]/2,w[r],mass,flux,expo,et,mm,mt])
                    if not h and not idx:em.append(rows[-1][2:6])
                idle()
    with open(out/'integrals.csv','w') as f:
        t=csv.writer(f);t.writerow('pollutant level_index row_zero x y dx burden_ug dry_ug_per_s exposure table_exposure mortality table_mortality'.split());t.writerows(rows)
    print('positive rows, max errors exposure and mortality',len(err),np.max(err,axis=0))
    for h in range(3):
        for what in ['PrimaryPM25','pSO4']:
            z=np.array([s[6:8] for s in rows if s[:2]==[what,h]])
            print(what,h,len(z),np.sum(z,axis=0),np.sum(z[:,0]>0))
    print('sources',np.array(em))
if __name__=='__main__': rows()
