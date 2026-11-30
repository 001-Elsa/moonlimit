"""Reproduce all local acceptance checks; writes command receipts and result JSON."""
import subprocess,json,sys,os,shutil,hashlib,platform
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
MOON=os.environ.get('MOON_BIN') or shutil.which('moon') or str(Path.home()/'.moon/bin/moon')
os.environ['MOON_BIN']=MOON
receipts=[]
(ROOT/'results').mkdir(exist_ok=True)
metadata={'python':sys.version,'platform':platform.platform(),'moon':subprocess.check_output([MOON,'version','--all'],text=True),'inputs':{str(p.relative_to(ROOT)):hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted((ROOT/'examples').glob('*.json'))}}
(ROOT/'results/validation-environment.json').write_text(json.dumps(metadata,indent=2))
def run(cmd,output=None):
 p=subprocess.run(cmd,cwd=ROOT,text=True,capture_output=True)
 receipts.append({'command':cmd,'exit_code':p.returncode,'stdout':p.stdout if output is None else 'saved to '+output,'stderr':p.stderr})
 (ROOT/'results/validation-receipts.json').write_text(json.dumps(receipts,indent=2))
 if p.returncode:raise RuntimeError(p.stdout+'\n'+p.stderr)
 if output:(ROOT/output).write_text(p.stdout)
 print('PASS',' '.join(cmd[:4]),output or '',flush=True)
run([MOON,'info']);run([MOON,'fmt']);run([MOON,'check','--deny-warn'])
run([MOON,'build','--target','js']);run([MOON,'build','--target','wasm'])
run([MOON,'test','--target','js']);run([MOON,'test','--target','wasm'])
run([sys.executable,'validation/cli-check.py'])
for file in ['applicability-check','finite-head-check','masked-head2-check','residual-gradient-check','upstream-gradient-check']:
 run(['node','validation/'+file+'.js'],'results/'+file+'.json')
for p in sorted((ROOT/'examples').glob('certified*.json')):
 run(['./run.sh',str(p)],'results/'+p.stem+'-result.json')
run(['./run.sh','examples/dynamics-curve.json'],'results/dynamics-curve-result.json')
run([sys.executable,'validation/final-check.py'],'results/final-check.json')
run([sys.executable,'validation/full-mixed-check.py'],'results/full-mixed-check.json')
print('ALL LOCAL ACCEPTANCE CHECKS PASSED')
