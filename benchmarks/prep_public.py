"""Distance matrices of the public data sets used by the RedZeD paper (arXiv 2606.06310, section 5), largest H1 and H2 size of each family.
Fixed before any run. The paper does not state seeds, the noise law or the grid spacing: here seed 0, uniform points on the sphere, Gaussian noise 0.05 per coordinate, spheres on a cubic grid 3 apart, Euclidean distances.
usage: prep_public.py rawdir outdir"""
import sys,os,json,numpy as np
from scipy.spatial.distance import cdist
raw,out=sys.argv[1]+'/',sys.argv[2]+'/pub/'; os.makedirs(out,exist_ok=True); info={}
def save(name,d,T=None):
    d=np.asarray(d,np.float32); d=np.minimum(d,d.T); np.fill_diagonal(d,0); r=float(d.max(1).min()); t=r if T is None else min(T,r)
    np.savez(out+name+'.npz',d=d,thresh=t); u=d[np.triu_indices(len(d),1)]; info[name]=dict(n=len(d),thresh=t,enclosing=r,pairs_kept=float((u<=t).mean()),tied_pairs=float(1-len(np.unique(u))/len(u))); print(name,info[name],flush=True)
rng=lambda:np.random.default_rng(0)
def ball(g,n,k): x=g.normal(size=(n,k+1)); return x/np.linalg.norm(x,axis=1,keepdims=True)+g.normal(scale=.05,size=(n,k+1))
def grid(g,n,m,k):
    s=int(np.ceil(n**(1/(k+1))-1e-9)); c=np.stack(np.meshgrid(*[np.arange(s)]*(k+1),indexing='ij'),-1).reshape(-1,k+1)[:n]*3.; return np.concatenate([ball(g,m,k)+q for q in c])
E=lambda x:cdist(x,x)
txt=lambda f:np.loadtxt(raw+f)
save('sphere_3_192',E(txt('sphere_3_192_points.dat'))); save('fractal_r_512',txt('fractal_r_distmat.txt')); save('dragon_2000',E(txt('dragon_2000.txt')))
x=txt('o3_1024.txt'); save('o3_1024',E(x)); save('o3_1024_t1.8',E(x),1.8); x=txt('o3_4096.txt'); save('o3_4096',E(x)); save('o3_4096_t1.4',E(x),1.4)
for n in (450,175): a=rng().random((n,n)); save(f'random_distance_{n}',np.triu(a,1)+np.triu(a,1).T)
save('noisy_sphere1_3800',E(ball(rng(),3800,1))); save('noisy_sphere2_900',E(ball(rng(),900,2))); save('grid_spheres1_5000',E(grid(rng(),250,20,1))); save('grid_spheres2_1680',E(grid(rng(),21,80,2)))
save('random_euclid2_12000',E(rng().random((12000,2)))); save('random_euclid10_6000',E(rng().random((6000,10)))); save('random_euclid10_1800',E(rng().random((1800,10))))
json.dump(info,open(out+'info.json','w'),indent=1)
