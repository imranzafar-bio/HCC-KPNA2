from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import subprocess,hashlib,csv
P=Path(__file__).resolve().parents[1]; I=P/'inputs'
libs=['GO_Biological_Process_2023','GO_Molecular_Function_2023','GO_Cellular_Component_2023','KEGG_2021_Human','Reactome_2022','MSigDB_Hallmark_2020']
jobs=[(l+'.gmt','https://maayanlab.cloud/Enrichr/geneSetLibrary?mode=text&libraryName='+l) for l in libs]
jobs += [('9606.protein.links.v12.0.txt.gz','https://stringdb-downloads.org/download/protein.links.v12.0/9606.protein.links.v12.0.txt.gz'),('9606.protein.info.v12.0.txt.gz','https://stringdb-downloads.org/download/protein.info.v12.0/9606.protein.info.v12.0.txt.gz'),('GSE14520_GPL3921_series_matrix.txt.gz','https://ftp.ncbi.nlm.nih.gov/geo/series/GSE14nnn/GSE14520/matrix/GSE14520-GPL3921_series_matrix.txt.gz'),('GSE14520_supp_listing.html','https://ftp.ncbi.nlm.nih.gov/geo/series/GSE14nnn/GSE14520/suppl/')]
def fetch(job):
 name,url=job; p=I/name
 r=subprocess.run(['curl','-fLsS','--max-time','120','-o',str(p),url],capture_output=True)
 h=hashlib.sha256()
 if p.exists():
  with p.open('rb') as f:
   for b in iter(lambda:f.read(1048576),b''): h.update(b)
 return [name,url,r.returncode,p.stat().st_size if p.exists() else 0,h.hexdigest() if p.exists() else '',r.stderr.decode()[:300]]
with ThreadPoolExecutor(max_workers=10) as ex:
 with open(P/'logs/public_downloads.tsv','w') as f:
  w=csv.writer(f,delimiter='\t');w.writerow(['file','url','exit','bytes','sha256','stderr'])
  for row in ex.map(fetch,jobs): w.writerow(row);f.flush();print(row,flush=True)
