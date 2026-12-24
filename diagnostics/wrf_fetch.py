from source import *
import zipfile
url='https://zenodo.org/records/166811/files/evaldata_v1.2.1.zip?download=1'
last=2284798178
def directory():
    return zipfile.ZipFile(__import__('io').BytesIO(get('wrftail',url,(last-300000,last-1)))).infolist()
def raw(b):
    n,h=struct.unpack_from('<HH',b,26)
    return b[30+n+h:]
def inflate(b):
    return zlib.decompressobj(-15).decompress(raw(b))
