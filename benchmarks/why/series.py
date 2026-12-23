# usage: series.py OUT_FOLDER   growing samples of known shapes, added to list.json: what theory says about the number of edges that need work can be checked there
#   flat2  uniform on the flat torus, two circles of radius 1 in R^4;  local: only up to a quarter of the way round (length 1.2), where the torus looks flat
#   ball3  uniform in the unit ball of R^3;  sphere2  uniform on the unit sphere, noise 0.02;  noise: independent uniform lengths, no geometry
import sys,json,numpy as np
O=sys.argv[1]; L=json.load(open(O+'/list.json')); g=np.random.default_rng(20261223); L['flat2']=[]; L['local2']=[]; L['ball3']=[]; L['sphere2']=[]; L['noise']=[]
def far(X): X=X.astype(np.float64); s=(X**2).sum(1); D=s[:,None]+s[None]-2*X@X.T; np.maximum(D,0,out=D); return np.sqrt(D,out=D)
def put(s,k,D,T=None):
    n=len(D); np.fill_diagonal(D,0); T=float(np.float32(D.max(1).min() if T is None else T)); I=np.tril_indices(n,-1); v=D[I].astype('<f4'); v[v>np.float32(T)]=2*T+1; o=f'{O}/{k}.bin'; v.tofile(o); L[s].append([k,o,repr(T),n])
for n in (300,600,1200,2400,4800):
    a,b=g.random((2,n))*2*np.pi; D=far(np.c_[np.cos(a),np.sin(a),np.cos(b),np.sin(b)]); put('flat2',f'flat2_{n}',D); put('local2',f'local2_{n}',D,1.2)
    X=g.normal(size=(n,3)); X/=np.linalg.norm(X,axis=1)[:,None]; put('sphere2',f'sphere2_{n}',far(X+g.normal(0,.02,(n,3)))); put('ball3',f'ball3_{n}',far(X*g.random(n)[:,None]**(1/3)))
for n in (60,90,120,150,175): D=np.triu(g.random((n,n)),1); put('noise',f'noise_{n}',D+D.T)
json.dump(L,open(O+'/list.json','w'),indent=0); print({s:len(L[s]) for s in L})
