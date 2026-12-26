"""Download the public inputs. JPL Horizons, Minor Planet Center, CNEOS fireballs, IERS, Polymarket. No keys."""
import json,urllib.request,urllib.parse,time,os,re
R=os.path.join(os.path.dirname(os.path.abspath(__file__)),'raw'); os.makedirs(R,exist_ok=True)
def get(url,data=None,hdr={}):
    for k in range(4):
        try:
            q=urllib.request.Request(url,data=data,headers={'User-Agent':'Mozilla/5.0',**hdr},method='GET')
            return urllib.request.urlopen(q,timeout=120).read()
        except Exception as e:
            print('retry',e); time.sleep(2)
    raise SystemExit('failed '+url)
def save(n,b): open(os.path.join(R,n),'wb').write(b); print(n,len(b))
def have(n): return os.path.exists(os.path.join(R,n))
HITS=['2008 TC3','2014 AA','2018 LA','2019 MO','2022 EB5','2022 WJ1','2023 CX1','2024 BX1','2024 RW1','2024 UQ','2024 XA1','2026 JN4','2026 RW1']
for d in ['2024 YR4']+HITS:
    n='obs_'+d.replace(' ','')+'.json'
    if not have(n):
        save(n,get('https://data.minorplanetcenter.net/api/get-obs',json.dumps({'desigs':[d],'output_format':['ADES_DF']}).encode(),{'Content-Type':'application/json'})); time.sleep(.2)
if not have('obscodes.html'): save('obscodes.html',get('https://www.minorplanetcenter.net/iau/lists/ObsCodes.html'))
if not have('fireballs.json'): save('fireballs.json',get('https://ssd-api.jpl.nasa.gov/fireball.api?date-min=2008-01-01&req-loc=true'))
if not have('eop.txt'): save('eop.txt',get('https://datacenter.iers.org/data/csv/finals2000A.all.csv'))
def hz(body,a,b,step,name):
    if have(name): return
    p={'format':'text','COMMAND':f"'{body}'",'OBJ_DATA':'NO','MAKE_EPHEM':'YES','EPHEM_TYPE':'VECTORS','CENTER':"'500@0'",'START_TIME':f"'{a}'",'STOP_TIME':f"'{b}'",'STEP_SIZE':f"'{step}'",'VEC_TABLE':'2','REF_SYSTEM':'ICRF','REF_PLANE':'FRAME','OUT_UNITS':'KM-S','CSV_FORMAT':'YES','VEC_LABELS':'NO'}
    t=get('https://ssd.jpl.nasa.gov/api/horizons.api?'+urllib.parse.urlencode(p)); assert b'$$SOE' in t,t[-800:]
    save(name,t); time.sleep(.2)
B={'10':'4d','1':'2d','2':'4d','399':'6h','301':'6h','4':'8d','5':'16d','6':'16d','7':'16d','8':'16d'}
for b,s in B.items(): hz(b,'2024-11-01','2033-03-01',s,f'hz_{b}_main.txt')
for d in HITS:
    y=json.load(open(os.path.join(R,'obs_'+d.replace(' ','')+'.json')))[0].get('ADES_DF') or []
    if not y: print('none',d); continue
    t=sorted(o['obstime'] for o in y); 
    import datetime as D
    a=D.datetime.fromisoformat(t[0][:10])-D.timedelta(3); e=D.datetime.fromisoformat(t[-1][:10])+D.timedelta(4)
    for b in B: hz(b,a.date(),e.date(),'2h' if b in('399','301') else '12h',f"hz_{b}_{d.replace(' ','')}.txt")

if not have('pid.json'): save('pid.json',get('https://cneos.jpl.nasa.gov/pi/pid.json'))
if not have('yr4_wiki.txt'): save('yr4_wiki.txt',get('https://en.wikipedia.org/w/index.php?title=2024_YR4&action=raw'))
if not have('poly.json'): save('poly.json',get('https://gamma-api.polymarket.com/public-search?q=asteroid&limit_per_type=50&events_status=closed'))
