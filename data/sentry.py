"""NASA/JPL published odds by date and number of measurements, from the table on Wikipedia's 2024 YR4 article (each row cites archived JPL pages)."""
import re,json,os
R=os.path.join(os.path.dirname(os.path.abspath(__file__)),'raw')
w=open(os.path.join(R,'yr4_wiki.txt')).read()
w=re.sub(r'<ref[^>]*/>|<ref.*?</ref>','',w,flags=re.S)
def tab(mark):
    i=w.find(mark); return w[w.rfind('{|',0,i):w.find('\n|}',i)]
rows=[]
for r in tab('JPL #34').split('\n|-')[1:]:
    d=re.search(r'(202\d) (\w{3})\w* (\d+)',r); o=re.search(r'\((\d+) obs',r); p=re.search(r'\(([\d.]+(?:e-?\d+)?)\s*(?:&nbsp;)?%\)',r); a=re.search(r'\n?\|+\s*(\d+) \(\d+ obs',r)
    n=re.search(r'JPL #(\d+)\]?\n',r); u=re.search(r'±\s*(?:\{\{val\|)?([\d.,]+)(?:\}\})?(?:&nbsp;|\s)*(million)?',r)
    if d and o: rows.append(dict(date='-'.join(d.groups()),obs=int(o[1]),arc=int(a[1]) if a else None,sol=int(n[1]) if n else None,sig3=(float(u[1].replace(',',''))*(1e6 if u[2] else 1)) if u else None,pct=float(p[1]) if p else None))
json.dump([{k:v for k,v in r.items() if k!='raw' and k!='odds'} for r in rows],open(os.path.join(R,'..','sentry.json'),'w'),separators=(',',':'))
print(len(rows),'published solutions')
