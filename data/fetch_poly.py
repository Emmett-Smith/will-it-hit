"""Polymarket price history for the three 'Will NASA estimate N%?' markets (public v2 API)."""
import json,urllib.request,urllib.error,os,re
R=os.path.join(os.path.dirname(os.path.abspath(__file__)),'raw')
out={}
for e in json.load(open(os.path.join(R,'poly.json')))['events']:
    if 'NASA' not in e['title']: continue
    m=e['markets'][0]; k=re.search(r'(\d)%',m['question']).group(1); tok=json.loads(m['clobTokenIds'])[0]; pts={}; cur=None
    while True:
        u=f'https://data-api.polymarket.com/v2/prices-history?token_id={tok}&interval=max'+(f'&cursor={cur}' if cur else '')
        r=json.loads(urllib.request.urlopen(urllib.request.Request(u,headers={'User-Agent':'Mozilla/5.0'}),timeout=30).read())
        for p in r['data']: pts[p['timestamp']]=p['price']
        cur=r.get('next_cursor') or (r.get('pagination') or {}).get('next_cursor')
        if not cur or not r['data']: break
    out[k]={'question':m['question'],'rules':m['description'],'volume':m.get('volume'),'closed':m.get('closedTime'),'price':sorted(pts.items())}
    print(k,len(pts),out[k]['price'][:1],out[k]['price'][-1:])
json.dump(out,open(os.path.join(R,'..','prices.json'),'w'))
print(out['3']['rules'])
