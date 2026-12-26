from pathlib import Path
import hashlib, urllib.request, csv
P=Path(__file__).resolve().parents[1]
for row in csv.DictReader((P/'geo_sources.tsv').open(),delimiter='\t'):
    f=P.parent/row['path']
    f.parent.mkdir(exist_ok=True,parents=True)
    if not f.exists():
        tmp=f.with_suffix('.download')
        urllib.request.urlretrieve(row['url'],tmp)
        tmp.replace(f)
    if hashlib.sha256(f.read_bytes()).hexdigest()!=row['sha256']:
        raise ValueError(f'Check GEO version or gzip encoding for {f}')
    print('Verified',f.name)
