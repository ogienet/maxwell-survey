# Looks for the 11 stars in the titles and summaries of all works that the index of DataCite holds, those on Zenodo among them.
# use: python datacite_lookup.py   (needs a connection to api.datacite.org; run for version 2 on December 26, 2026)
import csv, html, json, os, re, urllib.parse, urllib.request
here=os.path.dirname(os.path.abspath(__file__)); clean=lambda s: re.sub(r'\s+',' ',html.unescape(re.sub(r'<[^>]+>',' ',str(s or ''))))
koi={'KIC 7604328':['KOI-2458'],'KIC 10468885':['KOI-2589'],'KIC 7047824':['KOI-2806']}
def ask(q,n=25): return json.load(urllib.request.urlopen('https://api.datacite.org/dois?'+urllib.parse.urlencode({'query':q,'page[size]':n,'sort':'-created'}),timeout=60))
for x in csv.DictReader(open(os.path.join(here,'../../../candidates.csv'),encoding='utf8')):
    ids=[x['star'].split()[1],x['tic'].split()[1]]+([x['also_known_as']] if x['also_known_as'] else [])+koi.get(x['star'],[])
    d=ask(' OR '.join('"%s"'%i for i in ids)); rx=re.compile('|'.join(r'(?<!\d)%s(?!\d)'%re.escape(i) for i in ids)); print(x['name'],ids,d['meta']['total'],'answers')
    for a in d['data']:
        A=a['attributes']; s=' '.join(clean(t.get('title')) for t in A['titles'])+' | '+' '.join(clean(t.get('description')) for t in A['descriptions']); m=rx.search(s)
        if m: print('   ',A['created'][:10],A['doi'],m.group(0),'|',clean(A['titles'][0]['title'])[:110])
