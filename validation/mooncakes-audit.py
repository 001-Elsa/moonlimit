"""Fetch only Mooncakes public pages; preserve public function inventories for every active module."""
import concurrent.futures,subprocess,json,re,hashlib,time
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1];OUT=ROOT/'work/mooncakes-audit';OUT.mkdir(exist_ok=True)
index=json.loads((ROOT/'work/modules-index.json').read_text());active=[x for x in index if not x.get('yanked')]
pattern=re.compile(r'nngp|\bntk\b|neural.?tangent|infinite.?width|无限宽|无限头|initialization.{0,30}critical|critical.{0,30}initialization',re.I)
near=re.compile(r'attention|gaussian|neural|conv[12]d|interval|rootcover|autodiff|kernel|transformer|resnet',re.I)
def fetch(row):
 name=row['name'];stem=hashlib.sha256(name.encode()).hexdigest()[:16]+'_'+name.replace('/','__');filename=OUT/(name.replace('/','__')+'.html')
 cached=OUT/(stem+'.json')
 if not cached.exists():cached=OUT/(name.replace('/','__')+'.json')
 if cached.exists():
  saved=json.loads(cached.read_text())
  if 'error' not in saved and saved.get('module')==name:
   text=saved.get('readme','')+'\n'+'\n'.join(map(str,saved.get('public_functions',[])))
   saved['direct_terms']=sorted(set(pattern.findall(text)))
   return saved
 s=filename.read_text(errors='replace') if filename.exists() else ''
 try:
  records={}
  start=s.find('{"GET ');end=s.find('</script>',start)
  if start>=0:
   try:records=json.loads(s[start:end])
   except ValueError:pass
  if not records:
   for resource in ['resource','module_index']:
    target=OUT/(name.replace('/','__')+'.'+resource+'.raw.json')
    if not target.exists():
     subprocess.run(['curl','-L','--fail','-s','--max-time','12','https://assets.mooncakes.io/assets/'+name+'@'+row['version']+'/'+resource+'.json','-o',str(target)],capture_output=True)
    try:records[resource]=json.loads(target.read_text())
    except Exception:pass
   if not records:raise ValueError('both public resource endpoints unavailable')
  functions=[];readme='';packages=[]
  def walk(x):
   if isinstance(x,dict):
    if 'readme_content' in x:
     nonlocal_readme.append(x['readme_content'])
    if 'path' in x and 'values' in x:
     packages.append(x['path']);functions.extend(x.get('values',[]))
     for tp in x.get('types',[]):functions.extend(tp.get('methods',[]))
    for v in x.values():walk(v)
   elif isinstance(x,list):
    for v in x:walk(v)
  nonlocal_readme=[];walk(records);readme='\n'.join(nonlocal_readme)
  text=readme+'\n'+'\n'.join(str(v)for v in functions)
  record={'module':name,'version':row['version'],'public_packages':packages,'public_functions':functions,'readme':readme,
    'sha256':hashlib.sha256(json.dumps(records,sort_keys=True).encode()).hexdigest(),'direct_terms':sorted(set(pattern.findall(text))),'nearby':bool(near.search(text))}
  if not packages and not readme:record['error']='no public README or package inventory parsed'
  return record
 except Exception as e:return {'module':name,'version':row['version'],'error':str(e)}
records=[]
with concurrent.futures.ThreadPoolExecutor(max_workers=20) as pool:
 for rec in pool.map(fetch,active):
  records.append(rec)
  if len(records)%200==0:print('audited',len(records),'/',len(active),flush=True)
  (OUT/(hashlib.sha256(rec['module'].encode()).hexdigest()[:16]+'_'+rec['module'].replace('/','__')+'.json')).write_text(json.dumps(rec,ensure_ascii=False))
summary={'index_modules':len(index),'active_modules':len(active),'fetched':sum('error'not in r for r in records),
 'readme_available':sum(bool(r.get('readme')) for r in records),
 'package_inventory_available':sum(bool(r.get('public_packages')) for r in records),
 'readme_and_inventory_available':sum(bool(r.get('readme')) and bool(r.get('public_packages')) for r in records),
 'failures':[r for r in records if 'error'in r],'direct_candidates':[r['module']for r in records if r.get('direct_terms')],
 'nearby_candidates':[r['module']for r in records if r.get('nearby')],
 'scope':'public README and exported symbol inventory; function implementation semantics require targeted source review; no absolute novelty guarantee'}
(ROOT/'results/mooncakes-audit-summary.json').write_text(json.dumps(summary,ensure_ascii=False,indent=2))
print(json.dumps({k:v for k,v in summary.items()if k not in ['nearby_candidates','failures']},ensure_ascii=False),flush=True)
