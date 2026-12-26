# Background covariates (age, sex, report year) for all retained FAERS reports
import numpy as np, pandas as pd
W='/home/claude/rt/work/'; F='/home/claude/rt/faers_r1/'
rep=pd.read_parquet(W+'faers_reports.parquet')
keep=np.sort(rep.id.values.astype(np.int64))
def load(fn, names, cols):
    parts=[]
    for ch in pd.read_csv(F+fn, sep='$', header=None, names=names, dtype=str, quoting=3, on_bad_lines='skip', chunksize=3_000_000):
        ch=ch[ch.id.str.isdigit().fillna(False)]
        i=ch.id.astype(np.int64).values; m=np.isin(i,keep)
        d={'id':i[m]}
        for c in cols: d[c]=ch[c].values[m]
        parts.append(pd.DataFrame(d))
    return pd.concat(parts).drop_duplicates('id')
A=load('all_demo_agesex.txt.gz',['q','id','age','agecod','sex'],['age','agecod','sex'])
S=load('all_demo_slim.txt.gz',['q','id','case','fda'],['fda'])
a=pd.to_numeric(A.age,errors='coerce'); c=A.agecod.fillna('').str.upper().str.strip()
A['age_y']=np.select([c.isin(['YR','Y']),c=='DEC',c=='MON',c=='WK',c=='DY'],[a,a*10,a/12,a/52,a/365],np.nan)
A.loc[(A.age_y<0)|(A.age_y>110),'age_y']=np.nan
sx=A.sex.fillna('').str.upper().str.strip()
A['female']=np.where(sx=='F',1.0,np.where(sx=='M',0.0,np.nan))
S['year']=pd.to_numeric(S.fda.str[:4],errors='coerce')
B=rep[['id','deleted','jp']].merge(A[['id','age_y','female']],on='id',how='left').merge(S[['id','year']],on='id',how='left')
B.to_parquet(W+'faers_bg_covars.parquet')
print(len(B), B.age_y.notna().mean(), B.female.notna().mean(), B.year.describe())
