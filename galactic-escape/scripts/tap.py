from urllib.parse import urlencode
from scripts.archive import ROOT,batch

SERVICES={
 'gaia':'https://gea.esac.esa.int/tap-server/tap/sync',
 'eas':'https://eas.esac.esa.int/tap-server/tap/sync',
 'viz':'https://tapvizier.cds.unistra.fr/TAPVizieR/tap/sync',
 'simbad':'https://simbad.cds.unistra.fr/simbad/sim-tap/sync',
 'simbad2':'https://simbad.cfa.harvard.edu/simbad/sim-tap/sync',
 'mast':'https://mast.stsci.edu/vo-tap/api/v0.1/caom/sync',
 'irsa':'https://irsa.ipac.caltech.edu/TAP/sync',
 'esaHST':'https://hst.esac.esa.int/tap-server/tap/sync',
 'datalab':'https://datalab.noirlab.edu/tap/sync',
 'desi':'https://datalab.noirlab.edu/tap/sync',
 'esasky':'https://sky.esa.int/esasky-tap/tap/sync'
}
def tap(tasks,**kwargs):
    urls={}
    for key,(service,sql) in tasks.items():
        path=ROOT/'queries'/(key+'.adql')
        if path.exists() and path.read_text().strip()!=sql.strip():
            raise ValueError('Query name reused: '+key)
        path.write_text(sql.strip()+'\n')
        urls['tap/'+key+'.csv']=SERVICES[service]+'?'+urlencode(dict(REQUEST='doQuery', LANG='ADQL', FORMAT='csv',QUERY=sql.strip(),MAXREC=100000))
    return batch(urls,**kwargs)
