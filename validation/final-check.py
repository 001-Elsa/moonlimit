"""End-to-end acceptance. Independent spectral and RK4 references; no trained weights."""
import json, copy, subprocess, math, os, shutil
from fractions import Fraction
from pathlib import Path
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
MOON=os.environ.get('MOON_BIN') or shutil.which('moon') or str(Path.home()/'.moon/bin/moon')
base=json.loads((ROOT/'examples/certified-mixed.json').read_text())
def run(s):
 return subprocess.run([MOON,'run','--target','js','cmd/main','--',json.dumps(s)],cwd=ROOT,capture_output=True,text=True)
def dyadic(x):
 return (-1 if x['sign'] else 1)*Fraction(int(x['mantissa']))*Fraction(2)**x['exponent2']
def bounds(x):return dyadic(x['lower_exact']),dyadic(x['upper_exact'])
def contains(x,y,tol=1e-12):
 lo,hi=bounds(x);assert float(lo)-tol<=y<=float(hi)+tol,(float(lo),y,float(hi))
def matrix(x):return np.array([[v['estimate'] for v in row]for row in x])
def check_intervals(x):
 if isinstance(x,dict):
  if 'lower_exact'in x:
   lo,hi=bounds(x);assert lo<=hi;contains(x,x['estimate'])
  for v in x.values():check_intervals(v)
 elif isinstance(x,list):
  for v in x:check_intervals(v)
expected={p.stem for p in (ROOT/'examples').glob('certified*.json')}
missing=[name for name in expected if not (ROOT/'results'/f'{name}-result.json').is_file()]
assert not missing, f'Missing current example results: {missing}; run ./validate.sh'
reports={name:json.loads((ROOT/'results'/f'{name}-result.json').read_text()) for name in sorted(expected)}
for name,r in reports.items():
 check_intervals(r)
 assert len(r['layer_trace'])==10
 assert len(r['derivation'])==10
 assert r['critical']['no_coverage_gaps']
 assert len(r['output_kernels']['parameter_contributions'])==8
 for layer in r['layer_trace']:
  for key in ['nngp','ntk']:
   a=layer['kernels'][key];m=matrix(a)
   assert np.max(abs(m-m.T))<1e-10
   widths=max(float(bounds(v)[1]-bounds(v)[0]) for row in a for v in row)
   assert np.linalg.eigvalsh(m).min()>=-widths*len(m)-1e-10
 assert r['kernel_precision_attained']
 assert r['dynamics_precision_attained']==(name!='certified-multiclass')
r=reports['certified-mixed'];C=matrix(r['output_kernels']['nngp']);K=matrix(r['output_kernels']['ntk']);n=len(C);nt=len(base['labels']);y=np.array(base['labels'])
lambdas,Q=np.linalg.eigh(K[:nt,:nt]);spectral=[]
for p in r['dynamics']['points']:
 t=p['time'];E=(Q*np.exp(-lambdas*t))@Q.T
 inv=np.array([t if abs(l)<1e-14 else -math.expm1(-l*t)/l for l in lambdas])
 B=K[:,:nt]@((Q*inv)@Q.T);mean=B@y;P=np.eye(n);P[:,:nt]-=B;cov=P@C@P.T
 for i in range(n):
  contains(p['mean'][i],mean[i])
  for j in range(n):contains(p['covariance'][i][j],cov[i,j])
 # Independently integrate only the kernel ODE with RK4.
 f=np.zeros(n);h=t/2000
 def rhs(v):return K[:,:nt]@(y-v[:nt])
 for _ in range(2000):
  a=rhs(f);b=rhs(f+h*a/2);c=rhs(f+h*b/2);d=rhs(f+h*c);f+=h*(a+2*b+2*c+d)/6
 assert np.max(abs(f-mean))<1e-10
 spectral.append(dict(time=t,rk4_vs_spectral_max_error=float(np.max(abs(f-mean)))))
# Exact dyadic cover endpoints: total area/length, and no interior overlap.
for rr in reports.values():
 single=rr['critical']['single_parameter_cover']; intervals=sorted(bounds(c['feature_scale']) for c in single)
 assert all(a[1]==b[0] for a,b in zip(intervals,intervals[1:]))
 cells=rr['critical']['two_parameter_surface_cover'];boxes=[(bounds(c['feature_scale']),bounds(c['attention_scale']))for c in cells]
 if boxes:
  area=sum((a[1]-a[0])*(b[1]-b[0])for a,b in boxes)
  domain=(max(a[1]for a,b in boxes)-min(a[0]for a,b in boxes))*(max(b[1]for a,b in boxes)-min(b[0]for a,b in boxes))
  # Directed boundaries of initial decimal divisions can overlap by rounding ulps.
  assert abs(float(area-domain))<1e-23
  for i,(a,b) in enumerate(boxes):
   for c,d in boxes[:i]:assert float(min(a[1],c[1])-max(a[0],c[0]))<=1e-24 or float(min(b[1],d[1])-max(b[0],d[0]))<=1e-24
assert any(c['status']=='critical_fixed_point_cover'for c in reports['certified-critical-slice']['critical']['two_parameter_surface_cover'])
invalid=[]
def reject(name,mutate,expected):
 s=copy.deepcopy(base);s['critical']['refinement_depth']=0;mutate(s);p=run(s)
 assert p.returncode!=0 and expected in p.stdout+p.stderr,(name,p.stdout[-1000:],p.stderr[-1000:]);invalid.append(name)
reject('fixed heads',lambda s:s['limit'].update(attention_heads='fixed'),'limit requires')
reject('fractional head dimension',lambda s:s['limit'].update(head_dimension=1.5),'integer required')
reject('no topological limit',lambda s:s['limit'].update(order='simultaneous'),'limit requires')
reject('nonindependent weights',lambda s:s['initialization'].update(independent=False),'independent=true')
reject('invalid independence type',lambda s:s['graph'][0].update(independent='true'),'centered independent')
reject('nonzero mean',lambda s:s['initialization'].update(zero_mean=False),'zero_mean=true')
reject('unscaled weights',lambda s:s['graph'][0].update(scaling='none'),'fan-in')
reject('infinite variance family',lambda s:s['graph'][0].update(family='cauchy'),'unsupported')
reject('bounded finite fan-in',lambda s:s['graph'][0].update(family='uniform'),'finite fan-in')
reject('bounded bias',lambda s:s['graph'][0].update(bias_family='uniform'),'non-Gaussian biases')
reject('empty mask row',lambda s:s['graph'][6].update(mask=[[False,False],[True,True]]),'empty softmax')
reject('fractional convolution radius',lambda s:s['graph'][0].update(radius=1.5),'integer required')
reject('negative variance',lambda s:s['graph'][0].update(wvar=-1),'nonnegative')
reject('duplicate id',lambda s:s['graph'][1].update(id='stem'),'duplicate')
reject('forward reference',lambda s:s['graph'][0].update(input='readout'),'earlier node')
reject('shared attention parameters',lambda s:s['graph'][6].update(parameters='other'),'shared attention')
reject('attention group reused by linear',lambda s:s['graph'][-1].update(parameters='mixed/Q',input='activation'),'attention parameter group')
reject('parameter descendant reuse',lambda s:s['graph'][2].update(parameters='stem'),'own descendants')
reject('repeated block shape',lambda s:s['critical'].update(output='pool'),'preserve spatial')
reject('negative budget',lambda s:s['error_budget'].update(kernels=-1),'error budget')
reject('fractional class count',lambda s:s.update(loss='multiclass_cross_entropy',classes=2.5),'integer required')
reject('nonclass label',lambda s:s.update(loss='multiclass_cross_entropy',classes=2,labels=[.2]),'class indices')
# Identical accepted inputs produce identical equations and enclosures.
same=copy.deepcopy(base);same['critical']['refinement_depth']=0;same['times']=[0]
first=run(same);second=run(same);assert first.returncode==second.returncode==0
assert json.loads(first.stdout)==json.loads(second.stdout)
# Tight tolerance cannot be reported as success, including strong attention.
s=copy.deepcopy(base);s['error_budget'].update(kernels=1e-10,dynamics=1e-10,attention_cells=0);s['critical']['refinement_depth']=0;s['graph'][6].update(qvar=1.,kvar=1.);s['times']=[0]
p=run(s);assert p.returncode==0,p.stderr;failure=json.loads(p.stdout);assert failure['status']=='budget_undetermined'
(ROOT/'results/budget-undetermined-result.json').write_text(p.stdout)
# Independent Gaussian-initialized binary/multiclass kernel trajectories (sampling validation).
random_checks=[]
for name in ['certified-binary','certified-multiclass-small-readout']:
 rr=reports[name];cc=matrix(rr['output_kernels']['nngp']);kk=matrix(rr['output_kernels']['ntk']);binary=name=='certified-binary';classes=1 if binary else 3
 rng=np.random.default_rng(74021);z=rng.multivariate_normal(np.zeros(2),cc,size=(16384,classes)).transpose(0,2,1)
 labels=np.array([1]) if binary else np.array([2]);t=rr['dynamics']['points'][-1]['time'];f=z.copy();h=t/600
 def rhs_random(v):
  if binary:prob=1/(1+np.exp(-v[:,0,:]));target=np.ones((1,1))
  else:
   e=np.exp(v[:,0,:]-v[:,0,:].max(axis=1,keepdims=True));prob=e/e.sum(axis=1,keepdims=True);target=np.eye(classes)[labels]
  return -kk[:,0][None,:,None]*(prob-target)[:,None,:]
 for _ in range(600):
  aa=rhs_random(f);bb=rhs_random(f+h*aa/2);dd=rhs_random(f+h*bb/2);ee=rhs_random(f+h*dd);f+=h*(aa+2*bb+2*dd+ee)/6
 flat=f.reshape(len(f),-1);mean=flat.mean(axis=0);var=flat.var(axis=0,ddof=1);pt=rr['dynamics']['points'][-1]
 for i in range(flat.shape[1]):
  contains(pt['mean'][i],mean[i],tol=6*math.sqrt(var[i]/len(flat))+1e-9)
  se=np.std((flat[:,i]-mean[i])**2,ddof=1)/math.sqrt(len(flat));contains(pt['variance'][i],var[i],tol=6*se+1e-9)
 random_checks.append({'example':name,'gaussian_initial_draws':len(f),'kernel_rk4_steps':600,'moments_within_enclosure_plus_6_sampling_standard_errors':True})
result=dict(status='PASS',random_initialization_checks=random_checks,no_finite_parameter_updates=True,examples=list(reports),invalid_cases_rejected=invalid,
 squared_spectral_and_rk4=spectral,exact_endpoint_order_and_cover_checks=True,deterministic_repeat=True,
 strong_attention_tight_budget='budget_undetermined',multiclass_original='budget_undetermined',multiclass_small_readout='precision_attained')
print(json.dumps(result,indent=2))
