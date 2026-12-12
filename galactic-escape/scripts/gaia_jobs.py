"""Anonymous UWS jobs. Persist the job URL before polling and never delete a job."""
import json
import time
from pathlib import Path
import requests
from scripts.archive import ROOT,LOG,RAW,get,record,timestamp
URL='https://gea.esac.esa.int/tap-server/tap/async'
def job(key):
    path='queries/'+key+'.adql'
    rows=[json.loads(x) for x in LOG.read_text().splitlines()]
    urls=[x['job'] for x in rows if x.get('query')==path and x.get('job')]
    if urls:
        return urls[-1]
    sql=(ROOT/path).read_text()
    params=dict(REQUEST='doQuery',LANG='ADQL',QUERY=sql,FORMAT='csv',PHASE='RUN')
    r=requests.post(URL,data=params,allow_redirects=False,timeout=45)
    record(dict(file=key+'.async',url=URL,query=path,end=timestamp(),status=r.status_code,job=r.headers.get('Location')))
    r.raise_for_status()
    return r.headers['Location']
def watch(key):
    url=job(key)
    for attempt in range(100):
        r=requests.get(url+'/phase',timeout=25)
        phase=r.text.strip()
        if attempt%6==0:
            print(key,phase[:80],flush=True)
        if phase=='COMPLETED':
            return get('tap/'+key+'_uws.csv',url+'/results/result',timeout=180,limit=230000000)
        if phase not in ['QUEUED','EXECUTING','PENDING','RUN']:
            record(dict(file=key+'.async',url=url,end=timestamp(),error=phase[:200]))
            return
        time.sleep(12)
    record(dict(file=key+'.async',url=url,end=timestamp(),error='poll budget exhausted'))
if __name__=='__main__':
    import sys
    for key in sys.argv[1:]:
        watch(key)
