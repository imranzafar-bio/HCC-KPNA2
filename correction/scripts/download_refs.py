from pathlib import Path
import subprocess,concurrent.futures,hashlib,csv
P=Path(__file__).resolve().parents[1];R=P/'refs'
urls={
'MCPcounter_genes.txt':'https://raw.githubusercontent.com/ebecht/MCPcounter/master/Signatures/genes.txt',
'estimate_immune.gmt':'https://raw.githubusercontent.com/hanfeisun/estimate/master/inst/extdata/immune.gmt',
'estimate_stromal.gmt':'https://raw.githubusercontent.com/hanfeisun/estimate/master/inst/extdata/stromal.gmt',
'HPA_cancer.zip':'https://www.proteinatlas.org/download/cancer_data.tsv.zip',
'HPA_normal.zip':'https://www.proteinatlas.org/download/normal_tissue.tsv.zip',
'TRRUST_Transcription_Factors_2019.gmt':'https://maayanlab.cloud/Enrichr/geneSetLibrary?mode=text&libraryName=TRRUST_Transcription_Factors_2019',
'miRTarBase_2017.gmt':'https://maayanlab.cloud/Enrichr/geneSetLibrary?mode=text&libraryName=miRTarBase_2017'}
def get(t):
 n,u=t;p=R/n
 r=subprocess.run(['curl','-fLsS','--max-time','60',u,'-o',str(p)],capture_output=True)
 return n,u,r.returncode,p.stat().st_size if p.exists() else 0,hashlib.sha256(p.read_bytes()).hexdigest() if p.exists() else '',r.stderr.decode()[:200]
with concurrent.futures.ThreadPoolExecutor(max_workers=8) as ex:
 with open(P/'logs/references.tsv','w') as f:
  w=csv.writer(f,delimiter='\t');w.writerow(['file','url','exit','bytes','sha256','error'])
  for a in ex.map(get,urls.items()):w.writerow(a);f.flush();print(a,flush=True)
