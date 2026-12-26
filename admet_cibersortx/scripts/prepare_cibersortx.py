from pathlib import Path
import pandas as pd,numpy as np,hashlib,json,sys
P=Path(__file__).resolve().parents[1]
T=P/'tables'; L=P/'logs'
uploaded=Path(sys.argv[1]) if len(sys.argv)>1 else next(P.parent.glob('chat_files/*/expression_normalized.tsv'))
legacy=Path(sys.argv[2]) if len(sys.argv)>2 else L/'HiSeqV2.gz'
x=pd.read_csv(uploaded,sep='\t',index_col=0); x.columns=x.columns.str.replace('.','-',regex=False)
y=pd.read_csv(legacy,sep='\t',index_col=0);y=y.loc[:,y.columns.str.endswith('-01')];y.columns=y.columns.str[:12]
assert x.index.is_unique and x.columns.is_unique and y.index.is_unique and y.columns.is_unique
assert set(x.index)<=set(y.index) and set(x.columns)<=set(y.columns)
ref=y.loc[x.index,x.columns]
assert np.array_equal(x.values,ref.values)
meta=json.loads((L/'Xena_legacy_metadata.json').read_text());assert meta['unit']=='log2(norm_count+1)'
linear=np.expm1(x.values*np.log(2))
assert np.isfinite(linear).all() and (linear>=0).all()
assert np.allclose(np.log2(linear+1),x.values,rtol=0,atol=1e-12)
# No sample-specific normalization, no TPM assertion, no quantile normalization.
mixture=pd.DataFrame(linear,index=x.index,columns=x.columns);mixture.index.name='GeneSymbol'
mixture.to_csv(P/'CIBERSORTx_TCGA_LIHC_linear_RSEM_mixture.txt',sep='\t',float_format='%.8g')
risk=pd.read_csv(P.parent/'extension/inputs/archived_TCGA_risk.tsv',sep='\t').set_index('patient')
link=pd.DataFrame({'KPNA2_log2':x.loc['KPNA2']}).join(risk[['risk']]);link.index.name='Mixture';link.to_csv(T/'CIBERSORTx_sample_linkage.tsv',sep='\t')
with (T/'CIBERSORTx_input_QC.tsv').open('w') as f:
 f.write('metric\tvalue\n')
 for k,v in [('source','TCGA.LIHC.sampleMap/HiSeqV2 (2017-10-13)'),('source_units',meta['unit']),('output_units','linear RSEM normalized counts (not TPM)'),('genes',len(x)),('primary_tumour_samples',x.shape[1]),('exact_matching_values',x.size),('max_absolute_difference',float(np.abs(x-ref).to_numpy().max())),('duplicate_genes',x.index.duplicated().sum()),('duplicate_samples',x.columns.duplicated().sum()),('missing_values',x.isna().sum().sum()),('minimum',linear.min()),('maximum',linear.max()),('maximum_roundtrip_error',np.abs(np.log2(linear+1)-x.values).max()),('risk_matched',link.risk.notna().sum()),('source_archive_sha256',hashlib.sha256(legacy.read_bytes()).hexdigest()),('uploaded_file_sha256',hashlib.sha256(uploaded.read_bytes()).hexdigest())]:f.write(f'{k}\t{v}\n')
print((T/'CIBERSORTx_input_QC.tsv').read_text())
