from pathlib import Path
import json, sys, hashlib
import numpy as np, pandas as pd
here=Path(__file__).resolve().parent
src=here/'sources'
r=Path(sys.argv[1]) if len(sys.argv)>1 else here.parents[1]/'simulation results autodl'/'empirical'
out=r/'recomputed'; out.mkdir(exist_ok=True)
rawfile=src/'input_provenance/FRED-MD_2025m09.csv'
transform=src/'input_provenance/fred_md_tcode_mod.csv'
panel=src/'2026-11-12/major20_user_benchmarks_v2/calendar_interpolated.csv'
mapping=pd.read_csv(src/'2026-11-19/Table4_data_provenance_audit/official_vintage_column_comparison.csv')
mapping=mapping[mapping.vintage.eq(rawfile.name)].set_index('column')
digest=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
assert digest(rawfile)=='334ddbc963dc55fb5dbeeb798cfa3916885b519d463ddb81066494d13dbb15d9'
assert digest(panel)=='9519ccca3eb4174d7c51294971a555a7b8b08771541f5d865d7d6d8763e9ef64'
raw=pd.read_csv(rawfile)
codes={col:int(float(raw.iloc[0][col])) for col in raw.columns[1:]}
rules={1:'level',2:'level',3:'diff',4:'log',5:'log',6:'logdiff'}
assert [col for col in codes if codes[col]==7]==['NONBORRES']
assert all(rules[codes[col]]==row.transform_inferred for col,row in mapping.iterrows())
raw=raw.iloc[1:].copy(); raw.index=pd.to_datetime(raw.iloc[:,0],errors='coerce'); raw=raw[raw.index.notna()]
old=pd.read_csv(transform).set_index('sasdate'); old.index=pd.to_datetime(old.index)
assert old.shape==(780,125) and set(old.columns)==set(mapping.index)
z={}
for col in old:
 v=pd.to_numeric(raw[col],errors='coerce'); l=np.log(v.where(v>0))
 opts=dict(level=v,log=l,diff=v.diff(),logdiff=l.diff(),logdiff2=l.diff().diff(),
           pctdiff=v.pct_change(fill_method=None),diffpctdiff=v.pct_change(fill_method=None).diff())
 z[col]=opts[rules[codes[col]]].reindex(old.index)
calc=pd.DataFrame(z,index=old.index)
def compare(x,y):
 assert np.array_equal(x.isna().to_numpy(),y.isna().to_numpy())
 return float(np.nanmax(np.abs(x.to_numpy()-y.to_numpy())))
e1=compare(calc,old); assert e1<1e-7
# Use frozen rounded historical transformed source in production panel replay;
# this reconstructs the historical calendar, not a claim of old script identity.
frozen=pd.read_csv(panel).set_index('raw_month');frozen.index=pd.to_datetime(frozen.index)
keys=['ACOGNO','ANDENOx','TWEXAFEGSMTHx','UMCSENTx']
f=old.drop(columns=keys).loc['1962-07-01':'2024-12-01'].copy()
assert f.shape==(750,121) and f.index.equals(pd.date_range('1962-07-01','2024-12-01',freq='MS'))
miss=list(zip(*np.where(f.isna().to_numpy())))
assert sorted((f.index[i].strftime('%Y-%m-%d'),f.columns[j]) for i,j in miss)==[('2020-04-01','COMPAPFFx'),('2020-04-01','CP3Mx')]
for c in ['CP3Mx','COMPAPFFx']:
 f.loc['2020-04-01',c]=f.loc[['2020-03-01','2020-05-01'],c].mean()
f['month_id']=f.index.year*12+f.index.month-1
f['TARGET_Y']=f.CPIAUCSL
assert set(f.columns)==set(frozen.columns)
e2=compare(f[frozen.columns],frozen); assert e2<1e-8
pd.DataFrame({'retained_series':[x for x in f if x not in ['TARGET_Y','month_id']]}).to_csv(out/'fred_retained_121.csv',index=False)
pd.DataFrame({'series':['NONBORRES']+keys,'stage':['tcode 7']+['post-transformation missingness screen']*4}).to_csv(out/'fred_deleted_5.csv',index=False)
v=dict(vintage=rawfile.name,official_sha256=digest(rawfile),calendar_sha256=digest(panel),
       transform_max_abs=e1,calendar_max_abs=e2,calendar_rows=750,predictors=121,
       target='monthly log difference of CPIAUCSL; CPIAUCSL as predictor at an earlier date where not excluded',
       original_download_date='not established',note='Published tcode_mod reconstruction independently checked against archived per-column fingerprints, not the original historical constructor')
(out/'data_validation.json').write_text(json.dumps(v,indent=2)+'\n',encoding='utf-8')
print(json.dumps(v,indent=2))

