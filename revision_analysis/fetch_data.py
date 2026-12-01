"""Retrieve explicitly catalogued public revision assets and verify SHA-256."""
import argparse,concurrent.futures,hashlib,json,os,urllib.request,zipfile
from pathlib import Path

ROOT=Path(__file__).resolve().parents[1]
def sha(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for b in iter(lambda:f.read(1024*1024),b''):h.update(b)
    return h.hexdigest()
def fetch(a):
    dest=ROOT/a['repository_relative'];dest.parent.mkdir(parents=True,exist_ok=True)
    if dest.exists():
        if sha(dest)!=a['sha256']:raise ValueError('Existing asset hash mismatch: '+str(dest))
    else:
        temp=dest.with_suffix(dest.suffix+'.part')
        with urllib.request.urlopen(a['url'],timeout=120) as source,temp.open('wb') as out:
            while b:=source.read(1024*1024):out.write(b)
        if sha(temp)!=a['sha256']:raise ValueError('Downloaded asset hash mismatch: '+a['name'])
        temp.replace(dest)
    print('Verified '+a['name'],flush=True)
    if a['group']=='md':
        target=ROOT/'revision_data/md'
        with zipfile.ZipFile(dest) as z:
            manifest=json.loads(z.read('DISTRIBUTION_MANIFEST.json'))
            for row in manifest['files']:
                rel=Path(row['path'])
                if rel.is_absolute() or '..' in rel.parts:raise ValueError('Unsafe archive member')
                p=target/rel;p.parent.mkdir(parents=True,exist_ok=True);b=z.read(row['path'])
                if hashlib.sha256(b).hexdigest()!=row['distributed_sha256']:raise ValueError('Member checksum mismatch')
                if p.exists() and p.read_bytes()!=b:raise ValueError('Refusing to overwrite '+str(p))
                if not p.exists():p.write_bytes(b)
    return a['name']
def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--group',choices=['all','md','apc10','new_controls'],default='all');a=p.parse_args()
    catalogue=json.loads((ROOT/'revision_analysis/data_assets.json').read_text())
    rows=[r for r in catalogue['assets'] if a.group=='all' or r['group']==a.group]
    with concurrent.futures.ThreadPoolExecutor(max_workers=3) as pool:list(pool.map(fetch,rows))
    print('All selected public assets verified.')
if __name__=='__main__':main()
