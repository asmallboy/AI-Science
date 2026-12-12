from grav import *
a=pd.read_csv('grcheck.csv')
b=pd.DataFrame([one(pd.Series(dict(r._asdict(),dp_id=r.id))) if r.cache else r._asdict() for r in a.itertuples()]);print(b[['date','status','SOBJ NAME','SOBJ X','SOBJ Y','SOBJ OFFX','SOBJ OFFY','OBJECT']].head(17));b.drop(columns=['Index'],errors='ignore').to_csv('gravitycheck.csv',index=False)
