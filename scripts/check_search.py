"""How many papers does the literature search miss? The reference lists of six papers of Sections 4 to 8 are compared with the records of
the search. A reference counts as a paper on the topic when its title contains a word such as "dual-energy", "spectral",
"photon-counting", "K-edge", or "decomposition". Writes results/literature_search_check.json.

    python3 scripts/check_search.py
"""
import csv,re,json,subprocess,time
norm=lambda d:d.lower().strip()
rows=list(csv.DictReader(open('results/literature_corpus.csv'))); have={norm(r['doi']) for r in rows if r['doi']}
key=lambda s:re.sub(r'[^a-z0-9]','',re.sub('<[^>]+>','',s or '').lower()); titles={key(r['title']) for r in rows}
def get(u):
    out=subprocess.run(['curl','-s','-m','40',u],capture_output=True,text=True).stdout
    return json.loads(out) if out.startswith('{') else None
focus={'Roessl 2007':'10.1088/0031-9155/52/15/020','Mendonca 2014':'10.1109/tmi.2013.2281719','Niu 2014':'10.1118/1.4866386','Long 2014':'10.1109/tmi.2014.2320284','Mechlem 2018':'10.1109/tmi.2017.2726687','Xue 2021':'10.1109/tmi.2021.3051416'}
cands={}
for n,d in focus.items():
    w=get('https://api.openalex.org/works/doi:'+d)
    if not w: print(n,'not found'); continue
    refs=[x.rsplit('/',1)[1] for x in w['referenced_works']]; got=0
    for i in range(0,len(refs),50):
        q=get('https://api.openalex.org/works?per-page=50&select=doi,title,publication_year&filter=openalex_id:'+'|'.join(refs[i:i+50]))
        for x in (q or {'results':[]})['results']: got+=1; cands[key(x['title'])]=(x['doi'] or '',x['title'],x['publication_year'])
        time.sleep(.3)
    print(n,'references in OpenAlex',len(refs),'read',got)
topic=re.compile(r'(decompos|basis material|material (separation|select|quantif|identif|discrimin|classif)|dual.?energy|spectral|multi.?energy|energy.?(select|resol|discrim)|k-?edge|photon.?counting|polyenergetic|virtual (mono|non))',re.I)
ct=re.compile(r'(tomograph|\bct\b|x-?ray|radiograph)',re.I)
c={k:v for k,v in cands.items() if v[1] and topic.search(v[1])}
inn={k for k,v in c.items() if k in titles or norm(v[0].replace('https://doi.org/','')) in have}
print('unique references',len(cands),'about the topic by title',len(c),'found by the search',len(inn))
named=[k for k,v in c.items() if re.search('decompos|basis material',v[1],re.I)]
out=dict(source='OpenAlex',date=time.strftime('%Y-%m-%d',time.gmtime()),papers=focus,references=len(cands),on_topic=len(c),found=len(inn),
         named_decomposition=len(named),named_found=len([k for k in named if k in inn]),
         missed=[dict(year=v[2],title=v[1],doi=v[0]) for k,v in sorted(c.items(),key=lambda x:x[1][2]) if k not in inn])
json.dump(out,open('results/literature_search_check.json','w'),indent=1,ensure_ascii=False)
print({k:v for k,v in out.items() if isinstance(v,int)})
