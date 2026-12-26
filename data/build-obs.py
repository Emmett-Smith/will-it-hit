"""Raw Minor Planet Center records -> compact observation lists with submission times and telescope positions."""
import json,os,sys,re,datetime as D,html
H=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,H)
from mpctime import submitted
R=os.path.join(H,'raw'); RE=6378.137
site={}
for l in open(os.path.join(R,'obscodes.html'),encoding='utf8',errors='replace'):
    l=html.unescape(l)
    m=re.match(r'^([0-9A-Z][0-9A-Za-z]\d) +([\d.]+) *([\d.]+) *([+-][\d.]+)(.*)$',l[:30]+l[30:])
    if m: site[l[:3]]=(float(l[4:13]),float(l[13:21]),float(l[21:30]),l[30:].strip())
import math
hdr=open(os.path.join(R,'eop.txt')).readline().split(';'); iu=hdr.index('UT1-UTC'); dut={}
for l in open(os.path.join(R,'eop.txt')).read().split('\n')[1:]:
    c=l.split(';')
    if len(c)>iu and c[iu]: dut[int(float(c[0]))]=float(c[iu])
out={}; skipped=[]
for f in sorted(os.listdir(R)):
    if not f.startswith('obs_'): continue
    L=[]
    for o in json.load(open(os.path.join(R,f)))[0]['ADES_DF']:
        if o.get('deprecated'): skipped.append((f,o['stn'],'deprecated')); continue
        t=D.datetime.fromisoformat(o['obstime'].replace('Z','')); mjd=(t-D.datetime(1858,11,17)).total_seconds()/86400; i=int(mjd)
        e=dict(t=o['obstime'],s=o['stn'],ra=float(o['ra']),dec=float(o['dec']),sub=submitted(o['obsid']).strftime('%Y-%m-%dT%H:%M:%S'),cat=o['astcat'] or '',mag=float(o['mag']) if o['mag'] else None)
        if o.get('rmsra'): e['r']=[float(o['rmsra']),float(o['rmsdec'])]
        if o['pos1']: 
            q=[float(o['pos1']),float(o['pos2']),float(o['pos3'])]
            if o['sys']=='ICRF_KM': e['space']=q
            elif o['sys']=='ICRF_AU': e['space']=[x*149597870.7 for x in q]
            elif o['sys']=='WGS84': # roving observer: east longitude, latitude, height in metres
                lo,la,h=math.radians(q[0]),math.radians(q[1]),q[2]/1000; e2=.00669437999; N=RE/math.sqrt(1-e2*math.sin(la)**2)
                e['rove']=[(N+h)*math.cos(la)*math.cos(lo),(N+h)*math.cos(la)*math.sin(lo),(N*(1-e2)+h)*math.sin(la)]
            else: raise SystemExit(o['sys'])
        elif o['stn'] not in site: skipped.append((f,o['stn'],'no site')); continue
        if i in dut: e['u']=round(dut[i]+(dut.get(i+1,dut[i])-dut[i])*(mjd-i),5)
        L.append(e)
    L.sort(key=lambda e:e['t']); out[f[4:-5]]=L
used={e['s'] for L in out.values() for e in L}
S={k:[round(RE*v[1]*math.cos(math.radians(v[0])),4),round(RE*v[1]*math.sin(math.radians(v[0])),4),round(RE*v[2],4),v[3]] for k,v in site.items() if k in used}
json.dump(dict(sites=S,obs=out),open(os.path.join(H,'obs.json'),'w'),separators=(',',':'),ensure_ascii=False)
print({k:len(v) for k,v in out.items()},'skipped',skipped[:20],len(S))
print({k:v[3] for k,v in S.items() if k in('W74','H01','G37','F65','309','274','T09')})
