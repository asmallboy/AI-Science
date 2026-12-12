import pandas as pd
d=pd.read_csv('dual.csv');b=d.groupby(['tag','band','psf','prior','rad','bg']).agg(conv=('ok','all'),Amin=('A','min'),Amax=('A','max'),ga=('gainA','min'),gb=('gainB','min'),g108=('gain108','min'),g50=('gain50','min')).reset_index()
for k in ['ga','g108','g50']:b[k+'test']=b.conv&(b.Amin>.02)&(b.Amin>.6*b.Amax)&(b[k]>.1)
print(b.groupby(['tag','band','rad'])[['gatest','g108test','g50test']].sum());b.to_csv('dsummary.csv',index=False)
print(b.groupby(['tag','band','rad'])[['Amin','Amax','ga','g108','g50']].median().round(3))
