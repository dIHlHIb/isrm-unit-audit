"""Extract the first specific volume plane from the same evaluation release by streaming."""
from wrf_fetch import *
from reference import nc, getv, idle, np, out
def plane():
    off=next(e.header_offset+last-300000 for e in directory() if e.filename.endswith('InMAPData_v1.2.0.ncf'))
    d=zlib.decompressobj(-15)
    first=data('air.part')
    initial=d.decompress(raw(first))
    v=nc(initial)[2]['alt']
    assert v[1]==(27,336,444) and v[2]==5
    n=444*336
    pos=off+len(first);end=v[0]+4*n; count=len(initial)
    plane=b''
    while count<end:
        part=get('air'+str(pos)+'.chunk',url,(pos,pos+11999999))
        for j in range(0,len(part),200000):
            b=d.decompress(part[j:j+200000])
            plane+=b[max(v[0]-count,0):max(end-count,0)]
            count+=len(b);idle()
            if count>=end:break
        pos+=len(part)
    v=np.frombuffer(plane,'>f4').astype(float)
    assert len(v)==n and min(v)>.4 and max(v)<2
    print(count,min(v),max(v))
    np.save(out/'alt.npy',v)
if __name__=='__main__':plane()
