"""Independent finite-channel/head network: forward and reverse gradients, never training."""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
os.environ['VECLIB_MAXIMUM_THREADS']='1'
import json, math
from pathlib import Path
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
spec=json.loads((ROOT/'examples/certified-mixed.json').read_text())
report=json.loads((ROOT/'results/certified-mixed-result.json').read_text())
X=np.array(spec['samples']); N,T,D=X.shape
refC=np.array([[x['estimate'] for x in row] for row in report['output_kernels']['nngp']])
refK=np.array([[x['estimate'] for x in row] for row in report['output_kernels']['ntk']])
refGroups={g['parameters']:np.array([[x['estimate'] for x in row]for row in g['ntk']]) for g in report['output_kernels']['parameter_contributions']}

def conv(x,w,b,variance,bvariance):
    s=math.sqrt(variance/(3*x.shape[-1])); y=np.zeros((*x.shape[:-1],w.shape[-1]))
    for j in range(3):y+=np.roll(x,j-1,axis=1)@w[j]*s
    return y+math.sqrt(bvariance)*b

def conv_back(dy,x,w,variance,bvariance):
    s=math.sqrt(variance/(3*x.shape[-1])); dx=np.zeros_like(x);dw=np.zeros_like(w)
    for j in range(3):
        xx=np.roll(x,j-1,axis=1)
        dw[j]=np.einsum('nti,ntj->ij',xx,dy)*s
        dx+=np.roll(dy@w[j].T,1-j,axis=1)*s
    return dx,dw,dy.sum(axis=(0,1))*math.sqrt(bvariance)

def params(rng,w,h):
    return dict(stem=rng.normal(size=(3,D,w)),stem_b=rng.normal(size=w),
      branch1=rng.choice([-1.,1.],size=(3,w,w)),branch1_b=rng.normal(size=w),
      branch2=rng.uniform(-math.sqrt(3),math.sqrt(3),size=(3,w,w)),
      Q=rng.normal(size=(h,2,w)),K=rng.normal(size=(h,2,w)),V=rng.normal(size=(h,w)),
      O=rng.normal(size=(h,w)),readout=rng.normal(size=w))

def forward(p):
    w=len(p['readout']);h=len(p['O'])
    stem=conv(X,p['stem'],p['stem_b'],1.2,.1);a=np.maximum(stem,0)
    branch1=conv(a,p['branch1'],p['branch1_b'],.7,.05);b=np.maximum(branch1,0)
    branch2=conv(b,p['branch2'],np.zeros(w),.7,0)
    res=(a+.5*branch2)/math.sqrt(1.25)
    Q=np.einsum('ntc,hdc->nthd',res,p['Q'])*math.sqrt(.0001/w)
    K=np.einsum('ntc,hdc->nthd',res,p['K'])*math.sqrt(.0001/w)
    V=np.einsum('ntc,hc->nth',res,p['V'])*math.sqrt(.8/w)
    scores=np.einsum('nthd,nshd->nhts',Q,K)/math.sqrt(2)
    scores[:,:,0,1]=-np.inf
    exp=np.exp(scores-scores.max(axis=-1,keepdims=True));A=exp/exp.sum(axis=-1,keepdims=True)
    heads=np.einsum('nhts,nsh->nth',A,V)
    Z=np.einsum('nth,hc->ntc',heads,p['O'])/math.sqrt(h)
    pooled=Z.mean(axis=1);f=pooled@p['readout']*math.sqrt(.2/w)
    return f,(stem,a,branch1,b,res,Q,K,V,A,heads,pooled)

def gradients(p,cache,index):
    stem,a,b1,b,res,Q,K,V,A,heads,pooled=cache
    w=len(p['readout']);h=len(p['O']);gr={}
    dz=np.zeros((N,T,w));dz[index]=p['readout']*math.sqrt(.2/w)/T
    gr['readout']=pooled[index]*math.sqrt(.2/w)
    gr['O']=np.einsum('nth,ntc->hc',heads,dz)/math.sqrt(h)
    dh=np.einsum('ntc,hc->nth',dz,p['O'])/math.sqrt(h)
    da=np.einsum('nth,nsh->nhts',dh,V)
    dv=np.einsum('nhts,nth->nsh',A,dh)
    ds=A*(da-(da*A).sum(axis=-1,keepdims=True))
    dq=np.einsum('nhts,nshd->nthd',ds,K)/math.sqrt(2)
    dk=np.einsum('nhts,nthd->nshd',ds,Q)/math.sqrt(2)
    gr['Q']=np.einsum('nthd,ntc->hdc',dq,res)*math.sqrt(.0001/w)
    gr['K']=np.einsum('nthd,ntc->hdc',dk,res)*math.sqrt(.0001/w)
    gr['V']=np.einsum('nth,ntc->hc',dv,res)*math.sqrt(.8/w)
    dr=np.einsum('nthd,hdc->ntc',dq,p['Q'])*math.sqrt(.0001/w)
    dr+=np.einsum('nthd,hdc->ntc',dk,p['K'])*math.sqrt(.0001/w)
    dr+=np.einsum('nth,hc->ntc',dv,p['V'])*math.sqrt(.8/w)
    db,gr['branch2'],_=conv_back(dr*.5/math.sqrt(1.25),b,p['branch2'],.7,0)
    da2,gr['branch1'],gr['branch1_b']=conv_back(db*(b1>0),a,p['branch1'],.7,.05)
    _,gr['stem'],gr['stem_b']=conv_back((dr/math.sqrt(1.25)+da2)*(stem>0),X,p['stem'],1.2,.1)
    return gr

rng=np.random.default_rng(867352)
p=params(rng,8,16);f,cache=forward(p);g=gradients(p,cache,0)
fd={}
for name in p:
    ix=np.unravel_index(np.argmax(np.abs(g[name])),p[name].shape);old=p[name][ix];eps=1e-5
    p[name][ix]=old+eps;up=forward(p)[0][0]
    p[name][ix]=old-eps;down=forward(p)[0][0]
    p[name][ix]=old
    fd[name]=float(abs((up-down)/(2*eps)-g[name][ix]))
assert max(fd.values())<1e-7,fd
results=[]
for width in [12,40,128]:
    rng=np.random.default_rng(90210+width);trials=192;Cs=[];Ks=[];groups={k:[] for k in refGroups}
    for trial in range(trials):
        p=params(rng,width,2*width);_,cache=forward(p)
        pooled=cache[-1];Cs.append(.2/width*(pooled@pooled.T))
        grad=[gradients(p,cache,i) for i in range(N)]
        groupmat={name:np.array([[np.vdot(grad[i][name],grad[j][name]) for j in range(N)]for i in range(N)]) for name in p}
        groupmat['stem']+=groupmat.pop('stem_b');groupmat['branch1']+=groupmat.pop('branch1_b')
        for name in ['Q','K','V','O']:groupmat['mixed/'+name]=groupmat.pop(name)
        Ks.append(sum(groupmat.values()))
        for k in groups:groups[k].append(groupmat[k])
    cov=np.mean(Cs,axis=0);ntk=np.mean(Ks,axis=0)
    result=dict(width=width,heads=2*width,trials=trials,covariance=cov.tolist(),ntk=ntk.tolist(),
      covariance_rmse=float(np.sqrt(np.mean((cov-refC)**2))),ntk_rmse=float(np.sqrt(np.mean((ntk-refK)**2))),
      covariance_sampling_se=(np.std(Cs,axis=0,ddof=1)/math.sqrt(trials)).tolist(),
      ntk_sampling_se=(np.std(Ks,axis=0,ddof=1)/math.sqrt(trials)).tolist(),
      per_group_max_error={k:float(np.max(np.abs(np.mean(v,axis=0)-refGroups[k])))for k,v in groups.items()})
    results.append(result)
assert results[-1]['covariance_rmse']<.012,results[-1]
assert results[-1]['ntk_rmse']<.025,results[-1]
assert results[-1]['covariance_rmse']<results[0]['covariance_rmse'],results
assert results[-1]['ntk_rmse']<results[0]['ntk_rmse'],results
print(json.dumps(dict(no_parameter_updates=True,finite_difference_max_errors=fd,convergence=results),indent=2))
