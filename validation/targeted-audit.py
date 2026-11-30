"""Read current Mooncakes package interfaces and their linked source pages only."""
import json,subprocess,concurrent.futures,hashlib,re,html
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1];out=ROOT/'work/targeted-audit';out.mkdir(exist_ok=True)
index={r['name']:r for r in json.loads((ROOT/'work/modules-index.json').read_text())}
targets={'riantr/snn_mbt':['nn','attention','optim'],'chnlkw/moonxi-net':['grad','train','model'],'chnlkw/moonxi-net-gpu':['tensor','train'], 'walkzzz/owl_mbt':['neural'], 'Juwan-Hwang/moon-certified':['ml/gaussian_process','ml/mlp','ml/cnn','ml/transformer','ml/rnn_lstm','ml/svm'], 'Yuxiao-Bot/kernel-svm':[''], 'starAndHonor/flashmoon':['flash'], 'matrixlt/nn_ir':['','opt'], 'matrixlt/onnx':[''], 'logicore-code/moongrad':[''], 'lyjttio/moongrad':[''], 'Luna-Flow/autodiff':['forward'], 'Luna-Flow/floating':['interval'], 'CAIMEOX/moon_floating':['ctx/mp','libmp/libmpi'], 'LMK-ai-nb/rootcover':[''], 'IvanAXu/BlackBoxOptimization':['lib'], 'IvanAXu/BioSeqs':['src'], 'phjphj676/moon-online-models':[''], 'mizchi/webnn':[''], 'QUHONGYE-gif/modelhub':['nn'], 'Ankaluoer/moon-tensor':[''], 'soehi/moonlm':['model','engine']}
def get(url):
 file=out/(hashlib.sha256(url.encode()).hexdigest()+'.txt')
 if not file.exists():
  p=subprocess.run(['curl','-L','--fail','-s','--max-time','25',url],capture_output=True)
  if p.returncode:return None
  file.write_bytes(p.stdout)
 return file.read_text(errors='replace')
def fetch(pair):
 name,rel=pair;version=index[name]['version'];base='https://assets.mooncakes.io/assets/'+name+'@'+version+'/'+(rel+'/'if rel else '')
 r={'module':name,'version':version,'package':rel,'docs':'https://mooncakes.io/docs/'+name+('/'+rel if rel else ''),'sources':[]}
 raw=get(base+'package_data.json')
 if not raw:r['error']='package interface unavailable';return r
 try:data=json.loads(raw)
 except ValueError:r['error']='invalid interface response';return r
 entries=[]
 def walk(x):
  if isinstance(x,dict):
   if 'signature'in x:entries.append({k:x[k]for k in ['name','signature','docstring','loc']if k in x})
   for v in x.values():walk(v)
  elif isinstance(x,list):
   for v in x:walk(v)
 walk(data);r['entries']=entries
 pattern=re.compile('attention|gaussian|fit|predict|train|forward|backward|conv|compile|init|root|kernel|gradient|nnsvg|ego',re.I)
 hits=[x for x in entries if pattern.search(x.get('name',''))];r['relevant_entries']=hits
 files=[]
 priority_files={'IvanAXu/BioSeqs':['nnsvg.mbt'],'phjphj676/moon-online-models':['kernel_models.mbt'],'CAIMEOX/moon_floating':['core.mbt','advanced.mbt'],'matrixlt/nn_ir':['optimize.mbt']}
 ordered=sorted(entries,key=lambda x:0 if x.get('loc',{}).get('file') in priority_files.get(name,[]) else 1)
 selected=[x for x in ordered if x.get('loc',{}).get('file') in priority_files.get(name,[])]
 for x in selected+sorted(hits or entries,key=lambda x:0 if re.search(r'^(fit|train|forward|backward|nnsvg|ego|efficient_global|compile_gradient|kernel_value|multi_head_attention_forward)$',x.get('name',''),re.I) else 1):
  f=x.get('loc',{}).get('file')
  if f and f not in files:files.append(f)
 for f in files[:4]:
  url=base+f+'.html';source=get(url)
  if source:
   match=re.search(r'<pre><code[^>]*>([\s\S]*?)</code></pre>',source);plain=html.unescape(match.group(1)) if match else source;r['sources'].append({'file':f,'url':url,'sha256':hashlib.sha256(source.encode()).hexdigest(),'characters':len(plain),'text':plain})
 return r
with concurrent.futures.ThreadPoolExecutor(max_workers=12) as pool:
 records=list(pool.map(fetch,[(n,p)for n,ps in targets.items()for p in ps]))
(out/'records.json').write_text(json.dumps(records,ensure_ascii=False,indent=2))
summary={'packages_requested':len(records),'interfaces_read':sum('entries'in r for r in records),'source_pages_read':sum(len(r['sources'])for r in records),'failures':[{k:v for k,v in r.items()if k not in ['entries','sources']}for r in records if 'error'in r],'records':[{k:v for k,v in r.items()if k not in ['entries','sources','relevant_entries']}|{'source_urls':[s['url']for s in r['sources']],'relevant_interfaces':r.get('relevant_entries',[])} for r in records]}
(ROOT/'results/targeted-audit.json').write_text(json.dumps(summary,ensure_ascii=False,indent=2));print({k:v for k,v in summary.items()if k!='records'})
