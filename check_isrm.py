#!/usr/bin/env python3
"""Offline, read-only identification of known US ISRM values. See DETECTOR.md."""
import argparse, array, csv, hashlib, io, json, struct, sys, zipfile
from pathlib import Path
N=52411
HEIGHTS=('ground','low','high')
SP=('pSO4','PrimaryPM25')
SITES=(0,1101,2620,5241,7859,9434,10482)
K=57675864964/25651545921
FLOAT_K=(96.0632/64.0644)**2
DB=Path(__file__).with_name('isrm_signatures.json')
def check(b,msg):
    if not b: raise ValueError(msg)
def unpack(b,expected=5*N*4,itemsize=4):
    ver,_,flags,width,n,step,length=struct.unpack_from('<BBBBIII',b)
    check(n==expected and length==len(b) and width==itemsize and step>=width,'unsupported Blosc block')
    if flags&2: return b[16:]
    check(flags&1 and flags&16 and flags>>5==4,'need published Blosc/Zstd layout')
    out=bytearray()
    for i in range((n+step-1)//step):
        at=struct.unpack_from('<I',b,16+4*i)[0]
        size=struct.unpack_from('<I',b,at)[0]
        v=b[at+4:at+4+size]
        m=min(step,n-step*i)
        if size!=m:
            if sys.version_info<(3,14):raise ValueError("compressed Zarr requires Python 3.14 or later")
            from compression import zstd
            v=zstd.decompress(v)
        check(len(v)==m and m%width==0,'bad compressed block')
        raw=bytearray(m)
        for j in range(width):raw[j::width]=v[j*m//width:(j+1)*m//width]
        out+=raw
    return bytes(out)
def digest(v):return hashlib.sha256(v).hexdigest()
def zarr(get):
    for sp in SP:
        m=json.loads(get(sp+'/.zarray'))
        check(m['shape']==[3,N,N] and m['dtype']=='<f4' and m['order']=='C'
              and m['chunks']==[1,5,N] and not m['filters'],'unknown axes, shape or precision')
        for h in range(3):
            for j in SITES:
                b=get(f'{sp}/{h}.{j}.0')
                if m['compressor'] is not None:
                    check(m['compressor']['id']=='blosc','unsupported compression')
                    b=unpack(b)
                check(len(b)==20*N,'chunk length')
                yield f'{sp}/{h}/{j}',b[:min(5,N-5*j)*N*4]
def classic(f,slot=None,only=None):
    magic=f.read(4)
    check(magic in (b'CDF\1',b'CDF\2'),'requires NetCDF classic or 64-bit offset')
    def num(w=4):
        a=f.read(w)
        check(len(a)==w,'truncated NetCDF header')
        return int.from_bytes(a,'big')
    def padded(n):
        check(0<=n<8_000_000,'invalid attribute size')
        return f.read((n+3)//4*4)[:n]
    def name():return padded(num()).decode()
    def items():
        num()
        return range(num())
    def attrs():
        for _ in items():
            name()
            padded([0,1,1,2,4,4,8][num()]*num())
    records=num()
    dims=[(name(),num()) for _ in items()]
    attrs()
    variables={}
    for _ in items():
        key=name()
        dim=[dims[num()][1] for _ in range(num())]
        attrs()
        typ=num()
        num()
        pos=num(8 if magic[-1]==2 else 4)
        variables[key]=(dim,typ,pos)
    for sp in (SP if only is None else [only]):
        dim,typ,pos=variables[sp]
        if dim[0]==0 and records==1:dim[0]=1
        check(dim==[3 if slot is None else 1,N,N] and typ==5,'unexpected NetCDF dimensions')
        for h in (range(3) if slot is None else [slot]):
            for j in (SITES if slot is None else [0]):
                size=min(5,N-5*j)*N*4
                f.seek(pos+((h if slot is None else 0)*N+j*5)*N*4)
                v=array.array('f')
                v.frombytes(f.read(size))
                check(len(v)==size//4,'short row')
                v.byteswap()
                yield f'{sp}/{h}/{j}',v.tobytes()
def table(f):
    """Canonical binary64 values in native source order, ignoring display precision."""
    r=csv.DictReader(io.TextIOWrapper(f,encoding='latin1'))
    control=hashlib.sha256()
    sulfur=hashlib.sha256()
    pack=struct.Struct('>10d').pack
    pack6=struct.Struct('>6d').pack
    cols=[p+'_'+s+'_'+h for p in ['MM','MD'] for s in ['SO2','PM2.5'] for h in HEIGHTS]
    pc=['Location_'+d for d in 'WESN']+[x for x in cols if 'PM2.5' in x]
    sc=[x for x in cols if 'SO2' in x]
    n=0
    for d in r:
        if not d['cell_ID']:
            check(not any(d.values()),'partial record without source ID')
            continue
        n+=1
        check(int(d['cell_ID'])==n,'cell order or ID changed')
        control.update(pack(*(float(d[c]) for c in pc)))
        sulfur.update(pack6(*(float(d[c]) for c in sc)))
    check(n==N,'wrong row count')
    return {'control':control.hexdigest(),'SO2':sulfur.hexdigest()}
def classify(probes,db,sliced=False):
    seen=set()
    hits={'old','scaled64','scaled32','scaledFloat'}
    for key,v in probes:
        check(key not in seen,'duplicate probe')
        seen.add(key)
        ref=db['raw'][key]
        d=digest(v)
        if key.startswith('PrimaryPM25'):
            check(d==ref['old'],'primary particle control differs at '+key)
        else:
            hits&={k for k,t in ref.items() if d==t}
            check(hits,'sulfate mismatch or mixed conventions at '+key)
    expected={k for k in db['raw'] if not sliced or k.endswith('/0')}
    check(seen==expected,'missing probes')
    check(('old' in hits)==(len(hits)==1 and 'old' in hits),'ambiguous probes')
    return 'legacy-match' if 'old' in hits else 'K-scaled-match'
def compare_table(t,db):
    check(t['control']==db['table']['control'],'geometry or primary control differs')
    if t['SO2']==db['table']['SO2']:return 'legacy-match'
    if t['SO2'] in (db['table']['scaled'],db['table']['scaledFloat']):return 'K-scaled-match'
    raise ValueError('SO2 table differs from both exact signatures')
def inspect(path,db):
    if path.is_dir():
        if (path/'pSO4/.zarray').is_file():
            def get(name):return (path/name).read_bytes()
            return classify(zarr(get),db),'Zarr, 93 rows per species'
        def probes():
            for h in range(3):
                for sp in SP:
                    src=path/f'{sp}L{h}.nc'
                    if src.is_file():
                        with src.open('rb') as f: yield from classic(f,h,sp)
                    else:
                        with zipfile.ZipFile(str(src)+'.zip') as z,z.open(src.name) as f:
                            yield from classic(f,h,sp)
        return classify(probes(),db,True),'six NetCDF layers, first five rows per layer only'
    if zipfile.is_zipfile(path):
        with zipfile.ZipFile(path) as z:
            if 'pSO4/.zarray' in z.namelist():
                return classify(zarr(z.read),db),'Zarr ZIP, 93 rows per species'
            csvs=[s for s in z.namelist() if s.endswith('.csv')]
            if len(csvs)==1:
                with z.open(csvs[0]) as f:return compare_table(table(f),db),'MM and MD table only, 52,411 cells'
            if z.namelist()==['isrm_v1.2.1.ncf']:
                check(path.stat().st_size==12522061019,'unrecognized ZIP, unpack to test .ncf')
                with path.open('rb') as f:
                    check(hashlib.file_digest(f,'md5').hexdigest()=='c39d99ea0df0991bd1fde2c9f9af803d',
                          'different ZIP, unpack to test .ncf')
                return 'legacy-match','published v1.2.1 ZIP checksum only'
            raise ValueError('unrecognized ZIP')
    with path.open('rb') as f:
        if path.suffix.lower()=='.csv':
            return compare_table(table(f),db),'MM and MD table only, 52,411 cells'
        return classify(classic(f),db),'NetCDF, 93 rows per species'
def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('path',type=Path,help='matrix ZIP, .ncf, Zarr directory, six-layer directory, marginal CSV or its ZIP')
    args=p.parse_args()
    try:
        status,scope=inspect(args.path,json.loads(DB.read_bytes()))
        print(status,'|',scope)
        print('The inspected values match the published historical convention.' if status=='legacy-match'
              else 'The inspected values match the historical response multiplied by K for sulfur only.')
        print('This identifies file values only. Check any downstream scaling. No file was changed.')
        return 0
    except Exception as exc:
        print('inconclusive |',type(exc).__name__,str(exc)[:200])
        print('Do not infer a fix or rescale from this result.')
        return 2
if __name__=='__main__':sys.exit(main())
