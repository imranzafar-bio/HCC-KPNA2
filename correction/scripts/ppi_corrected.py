from pathlib import Path
import pandas as pd,numpy as np,networkx as nx
import matplotlib;matplotlib.use('Agg')
import matplotlib.pyplot as plt
P=Path(__file__).resolve().parents[1];I=P/'refs';T=P/'tables';F=P/'figures'
info=pd.read_csv(I/'9606.protein.info.v12.0.txt.gz',sep='\t'); gene_map=info.groupby('preferred_name')['#string_protein_id'].agg(list).to_dict()
sets={'immune':pd.read_csv(I/'immune_DEG.tsv',sep='\t').gene.tolist(),'signature':pd.read_csv(I/'model_rounded_coefficients.tsv',sep='\t').gene.tolist()}
genes=set(sum(sets.values(),[])); mapping={p:g for g in genes for p in gene_map.get(g,[])}
all_edges=[]
for chunk in pd.read_csv(I/'9606.protein.links.v12.0.txt.gz',sep=' ',chunksize=250000):
 x=chunk[(chunk.combined_score>=700)&chunk.protein1.isin(mapping)&chunk.protein2.isin(mapping)].copy()
 x['gene1']=x.protein1.map(mapping);x['gene2']=x.protein2.map(mapping);all_edges.append(x)
e=pd.concat(all_edges,ignore_index=True);e=e[e.gene1!=e.gene2];e[['a','b']]=np.sort(e[['gene1','gene2']].values,axis=1)
e=e.groupby(['a','b'],as_index=False).combined_score.max()
pd.DataFrame([(g,';'.join(gene_map.get(g,[])),len(gene_map.get(g,[]))) for g in sorted(genes)],columns=['gene','STRING_ids','mapping_count']).to_csv(T/'STRING_mapping.tsv',sep='\t',index=False)
summary=[]
for key,ls in sets.items():
 nodes=set(ls)&set(gene_map); edges=e[e.a.isin(nodes)&e.b.isin(nodes)];edges.to_csv(T/f'STRING_{key}_edges.tsv',sep='\t',index=False)
 G=nx.Graph();G.add_nodes_from(sorted(nodes));G.add_weighted_edges_from(edges[['a','b','combined_score']].itertuples(index=False,name=None))
 comps=list(nx.connected_components(G));comms=nx.community.louvain_communities(G,seed=42,weight='weight') if G.number_of_edges() else [{g} for g in G]
 mod={g:i+1 for i,c in enumerate(comms) for g in c};bt=nx.betweenness_centrality(G)
 tab=pd.DataFrame([(g,G.degree(g),bt[g],mod[g]) for g in G],columns=['gene','degree','betweenness','module']).sort_values(['degree','betweenness','gene'],ascending=[False,False,True]);tab.to_csv(T/f'STRING_{key}_nodes.tsv',sep='\t',index=False)
 summary.append([key,len(ls),len(nodes),G.number_of_edges(),len(comps),max(map(len,comps)),len(list(nx.isolates(G))),len(comms)])
 nx.write_graphml(G,T/f'STRING_{key}.graphml')
 # full signature; immune network display top 30 hubs plus KPNA2 neighbors as selected subnetwork.
 if key=='immune':
  select=set(tab.head(30).gene)|({'KPNA2'}|set(G.neighbors('KPNA2')) if 'KPNA2' in G else set())
  H=G.subgraph(select).copy()
 else:H=G.copy()
 pos=nx.spring_layout(H,seed=42,weight=None,k=1.5/np.sqrt(max(len(H),1)),iterations=150)
 fig,ax=plt.subplots(figsize=(11,9));nx.draw_networkx_edges(H,pos,alpha=.18,width=.8,ax=ax);nx.draw_networkx_nodes(H,pos,node_size=[80+15*G.degree(g) for g in H],node_color=[mod[g] for g in H],cmap='tab20',edgecolors='#444',linewidths=.4,ax=ax)
 labels={g:g for g in H if key=='signature' or g in set(tab.head(12).gene)|{'KPNA2','EZH2','AURKB'}}
 nx.draw_networkx_labels(H,pos,labels,font_size=8,ax=ax);ax.set_title(f'STRING v12.0 {key} '+('selected subnetwork' if key=='immune' else 'network')+' | confidence ≥ 0.700');ax.axis('off')
 for ext in ['png','pdf']:fig.savefig(F/f'STRING_{key}.{ext}',dpi=600,bbox_inches='tight')
 plt.close(fig)
summary=pd.DataFrame(summary,columns=['network','input_genes','mapped','edges','components','largest_component','isolates','modules']);summary.to_csv(T/'STRING_summary.tsv',sep='\t',index=False);print(summary)
