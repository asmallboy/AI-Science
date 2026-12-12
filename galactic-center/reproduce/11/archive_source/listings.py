from pathlib import Path
import subprocess,io,hashlib,gzip,concurrent.futures as cf,pandas as pd
koa='https://koa.ipac.caltech.edu/TAP/sync'
eso='https://archive.eso.org/tap_obs/sync'
region=' BETWEEN 266.412 AND 266.422 AND dec BETWEEN -29.012 AND -29.003'
obsreg=' WHERE s_ra'+region.replace('AND dec','AND s_dec')
queries={
'nirc':(koa,"SELECT koaid,filehand,object,ra,dec,filter,elaptime,rotposn,utdatetime FROM koa_nirc2 WHERE ra"+region+" AND camname='narrow' AND koaid > 'N2.20240418'"),
'os':(koa,"SELECT koaid,filehand,object,ra,dec,ifilter,elaptime,pa_imag,utdatetime FROM koa_osiris WHERE ra"+region+" AND koaid LIKE 'OI.202%' AND koaid > 'OI.20240418'"),
'eris':(eso,"SELECT dp_id,obs_creator_did,proposal_id,t_min,t_exptime,s_ra,s_dec,access_estsize,dataproduct_type,filter FROM ivoa.obscore"+obsreg+" AND instrument_name='ERIS'"),
'gravity':(eso,"SELECT dp_id,dataproduct_subtype,obs_creator_did,proposal_id,t_min,t_exptime,s_ra,s_dec,access_estsize FROM ivoa.obscore"+obsreg+" AND instrument_name='GRAVITY' AND t_min>60676"),
'naco':(eso,"SELECT dp_id,mjd_obs,object,ra,dec,det_dit,det_ndit,exposure,filter_path,dp_type,ins_mode,access_estsize,tel_ambi_fwhm_start FROM dbo.raw WHERE ra"+region+" AND instrument='NAOS+CONICA' AND dp_cat='SCIENCE' AND mjd_obs BETWEEN 55300 AND 58580 AND dp_type='OBJECT' AND ins_mode='IMAGING' AND filter_path='Ks' AND det_dit>=3")
}
def query(k):
 base,q=queries[k]
 f=Path(k+'.sql');f.write_text(q)
 r=subprocess.run(['curl','-G','-sSL',base,'-m','70','--retry','1','--data-urlencode','REQUEST=doQuery','--data-urlencode','LANG=ADQL','--data-urlencode','FORMAT=csv','--data-urlencode','MAXREC=100000','--data-urlencode','QUERY='+q],capture_output=True)
 b=r.stdout
 if b[:20].lower().startswith((b'koaid',b'dp_id',b'"koaid',b'"dp_id')):
  a=pd.read_csv(io.BytesIO(b));print(k,len(a),len(b),flush=True)
  if len(b)>2000000: a=a[(a['filter_path'].str.contains('Ks|H',na=False)) & (a.det_dit>=3)] if k=='naco' else a
  a.to_csv(k+'.csv.gz',index=False)
 else:print(k,r.stderr[:100],b[:250],flush=True)
if __name__=='__main__':
 with cf.ThreadPoolExecutor(4) as ex:list(ex.map(query,queries))
