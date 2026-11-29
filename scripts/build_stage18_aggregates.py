from pathlib import Path
import json,pandas as pd,numpy as np,subprocess
from sklearn.metrics import roc_curve,precision_recall_curve
from dashboard.loader import _text_sha256
R=Path.cwd(); D=R/'dashboard/data'; T=R/'outputs/tables'
rows={}
def save(name,df,src):
 f=D/(name+'.csv');df.to_csv(f,index=False,lineterminator='\n')
 rows[name]=dict(file=f.name,columns=list(df),sha256=_text_sha256(f),source=src,redistribution='owner review required')
def get(name,src,cols=None):
 save(name,pd.read_csv(R/src,usecols=cols),src)
get('cohorts','outputs/tables/stage09/feature_qc_summary.csv')
get('panel','manuscript/tables/biomarker_evidence_summary.csv')
get('models','manuscript/tables/nested_cv_summary.csv')
get('network','outputs/tables/biology/network_edges_biology.csv')
dfs=[]
for dataset in ['GSE63061','GSE63060','GSE125583']:
 d=pd.read_csv(T/f'stage11/{dataset}_differential_expression.csv',usecols=['feature_id','symbol','effect','fdr'])
 dfs.append(d[d.fdr<.05].assign(dataset=dataset))
save('de',pd.concat(dfs),'outputs/tables/stage11/*_differential_expression.csv; valid q < .05')
ds=[]
for n,p in [('GO','stage12/GO_BP'),('Reactome','biology/reactome')]:
 d=pd.read_csv(T/(p+'_significant.csv.gz')).rename(columns={'q_global':'q','term_name':'term'})
 ds.append(d[['lnc_entrez','direction','term','q','fold_enrichment']].assign(database=n))
save('terms',pd.concat(ds),'stage12 GO_BP_significant (CC BY 4.0) and biology reactome_significant (CC0); KEGG omitted')
o=pd.read_csv(T/'stage15/oof_selection_procedure.csv')
x,y,_=roc_curve(o.true_label,o.oof_probability_ad);pr,rec,_=precision_recall_curve(o.true_label,o.oof_probability_ad)
save('curves',pd.concat([pd.DataFrame(dict(x=x,y=y,curve='ROC')),pd.DataFrame(dict(x=rec,y=pr,curve='PR'))]),'stage15/oof_selection_procedure.csv; aggregate coordinates')
m=json.loads((T/'stage15/selection_procedure.json').read_text())['metrics']
save('metrics',pd.DataFrame([m]),'outputs/tables/stage15/selection_procedure.json')
p=pd.read_csv(D/'panel.csv').probe.tolist()
x=pd.read_parquet(R/'data/processed/stage10/GSE63061_validated_lncrna.parquet',columns=p)
save('ranges',x.quantile([0,.5,1]).T.set_axis(['min','median','max'],axis=1).rename_axis('probe').reset_index(),'GSE63061 discovery expression; aggregate input ranges')
(D/'manifest.json').write_bytes(json.dumps(rows,indent=2).encode('utf-8'))
