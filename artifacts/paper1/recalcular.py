"""python recalcular.py directorio_inputs directorio_salida"""
import itertools, sys, hashlib, json
from pathlib import Path
import pandas as pd
import numpy as np
root,out=map(Path,sys.argv[1:]);out.mkdir(exist_ok=True,parents=True)
base=root/'experiments/c1'
c=base/'confirmation/canonical'
def save(name,rows):pd.DataFrame(rows).to_csv(out/(name+'.csv'),index=False)
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
hashes=[]
for p in root.rglob('*.json'):
 try:d=json.loads(p.read_text())
 except ValueError:continue
 def visit(x):
  if isinstance(x,list):
   for y in x:visit(y)
  if isinstance(x,dict):
   if isinstance(x.get('path'),str) and 'sha256' in x:
    path=root/x['path'];hashes.append(dict(manifest=p.name,file=x['path'],status=('ok' if sha(path)==x['sha256'] else 'mismatch') if path.is_file() else 'not supplied'))
   for y in x.values():visit(y)
 visit(d)
a=json.loads((c/'canonical_audit.json').read_text())
for k,p in [('canonical',c/'c1_canonical.csv'),('weq',c/'c1_weq.csv'),('costs',base/'amendment01/primitive_costs_v2.csv')]:
 assert a[k+'_sha256']==sha(p);hashes.append(dict(manifest='canonical_audit',file=p.name,status='ok'))
save('integridad',hashes)
r=pd.read_csv(c/'c1_weq.csv',float_precision='round_trip'); costs=pd.read_csv(base/'amendment01/primitive_costs_v2.csv',float_precision='round_trip')
key=['instance_id','start_kind','start_id','rho_x','seed'];pair=key+['method']
assert len(r)==99750 and r.phase.eq('confirmation').all() and r.groupby(pair).size().eq(7).all()
r=r.merge(costs,on=['problem','family','n','N','precond','threads'],validate='many_to_one')
comp=['F','JVP','D2','prec','setup']
for k in comp:r[k]=(r['t_setup'] if k=='setup' else r['n_'+k]*r['c_'+k])/r.c_JVP
assert np.allclose(r[comp].sum(axis=1),r.W_eq,rtol=1e-12)
assert (r.groupby(pair)[comp[:-1]].nunique().max()==1).all()
m=r.groupby(pair).median(numeric_only=True);meta=r.drop_duplicates(key).set_index(key)[['family','param']].sort_index()
C=m.xs('cheb',level='method');N=m.xs('nk',level='method');R=m.xs('rec',level='method')
assert C.index.equals(N.index) and meta.index.equals(N.index)
meta['n']=N.n;meta['base']=meta.index.get_level_values('instance_id');f=meta.family.to_numpy()
X=C[comp].to_numpy();Y=N[comp].to_numpy(); D=X-Y
def gm(a):return np.exp(np.log(a).mean())
def stats(a):return dict(N=len(a),gm=gm(a),wins=(a<1).sum(),**dict(zip(['p10','p25','p50','p75','p90'],np.quantile(a,[.1,.25,.5,.75,.9]))))
def masks():return [('ALL',np.ones(len(f),bool))]+[(g,f==g) for g in sorted(set(f))]
rows=[]
for h in [0,.1,.2,.3]:
 for w in sorted(set([tuple(np.ones(5))] if h==0 else [tuple(1+h*np.eye(5)[j]*s) for j in range(5) for s in [-1,1]]+[tuple(1+h*np.array(v)) for v in itertools.product([-1,1],repeat=5)])):
  # common c_JVP denominator cancels for each paired ratio
  ratio=(X*w).sum(axis=1)/(Y*w).sum(axis=1)
  for g,b in masks():rows.append(dict(delta=h,**dict(zip(comp,w)),family=g,**stats(ratio[b])))
save('sensibilidad',rows)
rows=[];summ=[];frac=[]
for label,ix in [('B1_JVP',[1]),('B2_JVP_PC',[1,3]),('B3_JVP_PC_D2',[1,3,2])]:
 lc=X[:,ix].sum(axis=1);ln=Y[:,ix].sum(axis=1);a=X[:,[i for i in range(5) if i not in ix]].sum(axis=1)-Y[:,[i for i in range(5) if i not in ix]].sum(axis=1);l=lc-ln;s=np.divide(-a,l,out=np.full_like(a,np.nan),where=l!=0)
 cls=np.select([(s>0)&(s<1),(a==0)&(l==0),(a<=0)&(a+l<=0)],['alcanzable','igualdad_degenerada','siempre_mejor'],'siempre_peor')
 for g,b in masks():
  z=s[b&(cls=='alcanzable')];summ.append(dict(escenario=label,familia=g,N=sum(b),alcanzable=len(z),siempre_peor=sum(b&(cls=='siempre_peor')),siempre_mejor=sum(b&(cls=='siempre_mejor')),igualdad=sum(b&(cls=='igualdad_degenerada')),s_p10=np.quantile(z,.1) if len(z) else None,s_p50=np.median(z) if len(z) else None,s_p90=np.quantile(z,.9) if len(z) else None))
  for red in [.1,.2,.3,.4,.5,.6,.8,.9,.95,.99,1]:frac.append(dict(escenario=label,familia=g,reduccion=red,paridad_o_mejor=sum((a+(1-red)*l)[b]<=0),N=sum(b)))
 for idx,cl,sv in zip(C.index,cls,s):rows.append(dict(zip(key,idx),escenario=label,clase=cl,s=sv))
save('bilateral_pares',rows);save('bilateral_resumen',summ);save('bilateral_cobertura',frac)
ratio=C.W_eq/N.W_eq
rows=[]
for label,by in [('familia',['family']),('tamaño',['family','n']),('param',['family','param']),('base',['base'])]:
 for name,frame in meta.groupby(by):
  ix=frame.index;rows.append(dict(grupo=label,valor=str(name),**stats(ratio.loc[ix]),leave_out=gm(ratio.drop(ix)),tiempo=gm(C.loc[ix].t_total/N.loc[ix].t_total),externas=gm(C.loc[ix].nonlinear_iters/N.loc[ix].nonlinear_iters),JVP=gm(C.loc[ix].n_JVP/N.loc[ix].n_JVP)))
save('robustez_grupos',rows)
logs=np.log(ratio).groupby(meta.base).mean()
rng=np.random.default_rng(20261029)
def draw(table):
 ids=rng.integers(len(table),size=(10000,len(table)))
 return table['sum'].to_numpy()[ids].sum(axis=1),table['count'].to_numpy()[ids].sum(axis=1)
t=np.log(ratio).groupby(meta.base).agg(['sum','count'])
num,den=draw(t); bm=[draw(t.loc[meta[b].base.unique()]) for g,b in masks()[1:]]
res=[]
for name,y in [('bases',num/den),('estratificado',sum(n for n,d in bm)/sum(d for n,d in bm)),('familias_iguales',np.mean([n/d for n,d in bm],axis=0))]:
 est=gm(ratio) if name!='familias_iguales' else np.exp(np.log(ratio).groupby(f).mean().mean())
 res.append(dict(esquema=name,estimador=est,low=np.exp(np.quantile(y,.025)),high=np.exp(np.quantile(y,.975))))
save('cluster',res)
rows=[]
for g,b in masks():
 z=D[b].sum(axis=0)
 for k,i in zip(comp,range(5)):rows.append(dict(family=g,component=k,delta_weq=z[i],fraction=z[i]/z.sum(),mean_paired_share=np.mean(D[b,i]/D[b].sum(axis=1))))
save('descomposicion',rows)
print(pd.DataFrame(summ).query("familia=='ALL'").to_string(index=False));print(pd.DataFrame(res));print('wins time',sum(C.t_total<N.t_total),'H3',sum(R.n_JVP<C.n_JVP),'counts',r.groupby('method').success.sum().to_dict())
# Independent lower envelope; applies even if multipliers vary between keys.
lower=(D-.30*np.abs(D)).sum(axis=1)
assert lower.min()>0
cells=meta.copy();cells['distance']=r.drop_duplicates(key).set_index(key).distance.reindex(meta.index)
cells['logratio']=np.log(ratio).values
by=cells.reset_index().groupby(['family','n','base','start_kind','distance']).logratio.mean()
assert len(by)==375 and by.min()>0
cells_out=np.exp(by).rename('gm_W').reset_index()
cells_out.to_csv(out/'regimenes.csv',index=False)
unilateral=(N.W_eq-(C.W_eq-C.JVP-C.prec))/(C.JVP+C.prec)
print('unilateral median',unilateral.median(),'min cube gap',lower.min())
for filename,expected in json.loads((base/'confirmation/analysis/analysis_manifest.json').read_text())['outputs_sha256'].items():
 assert sha(base/'confirmation/analysis'/filename)==expected
