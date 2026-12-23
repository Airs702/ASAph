"""The formal timing: the same matrices for every program, one process at a time, the programs taking turns. The script as it ran on 2026-12-23; the folders in it are those of that machine.
A quiet gate every fifth block; a cell is measured again (up to three times) when somebody else used more than one core.   usage: formal.py SET REPETITIONS [LIMIT]     sets: H1 H2 pair1 pair2 size1 size2 big2 pub1 pub2
Called from Python, clock around the call (child_py.py; in dimension 1 the first matrix of a process is run once before the clock starts, in dimension 2 there is no such run):
  new16 new1 this engine, 16 / 1 threads, modulo 47, bars only; new1c the same with cocycles, 1 thread; new1m2 modulo 2 (public data only)
  old16 old1 canns-lib of 12-22, first repetition only: is the machine as fast as on that day?
As programs, clock from start to exit, so reading the float32 triangle and printing the bars are included:
  prog47 prog2 this engine, 1 thread; pcph PCPH 0.1.0 (3105d50), 1 thread; forest1 ripser-forest 21833d1, its sparse program, 1 thread; forest16 its parallel program, 16 threads. The last three know modulo 2 only.
Environment: NEWPY and NEWPROG are the Python and the program of the engine to time, NAMED=1 says that the program has named options, ARMS chooses the programs, TAG is a mark in the names of the results.
The first run timed a trial build, the second (TAG=_ew) the build of this repository. In both NEWPY had a module canns_lib.ripser that passes the call on to the engine.
Limits: 600 s for one matrix, 80 GB of address space (public data 50 GB). In the size sets a program that ran out of time is not tried on larger matrices. Public data: a cell of more than 120 s, out of time or failed is not repeated."""
import sys,os,json,re,time,subprocess,resource,shutil,tempfile,numpy as np
HOME=os.path.expanduser('~/ASA_agent/'); B=HOME+'BENCH_20261216/'; sys.path.insert(0,B)
from guard import quiet,_stat,HZ
H=os.path.dirname(os.path.abspath(__file__))+'/'; NEW=os.environ.get('NEWPY',HOME+'R1_20261223/venv/bin/python'); PROG=os.environ.get('NEWPROG',HOME+'R1_20261223/cli/bars14'); O9='/dev/shm/opus_o9/venv/bin/python'; X=HOME+'NEWENG_20261223/bin/'
PY=dict(new16=(NEW,16,47,0),new1=(NEW,1,47,0),new1c=(NEW,1,47,1),new1m2=(NEW,1,2,0),old16=(O9,16,47,0),old1=(O9,1,47,0))
def prog(a,b,t,md):
    m=str(md)
    own=lambda p:[PROG,'--dim',m,'--modulus',p,'--threshold',t,b] if os.environ.get('NAMED') else [PROG,b,t,'print',m,p]
    return {'prog47':own('47'),'prog2':own('2'),'pcph':[X+'ph_cli',b,'--format','binary','--maxdim',m,'--threshold',t],
            'forest1':[X+'ripser-forest-sparse','--format','binary','--dim',m,'--threshold',t,b],'forest16':[X+'ripser-forest-parallel','--threads','16','--dim',m,'--threshold',t,b]}[a]
s,reps=sys.argv[1],int(sys.argv[2]); lim=int(sys.argv[3]) if len(sys.argv)>3 else 0; md=int(s[-1]); cap,slow=600,120; step=1; pub=s[:3]=='pub'; size=s[:-1] in('size','big'); mem=50e9 if pub else 80e9
rd=lambda f:[json.loads(l) for l in open(f)] if os.path.exists(f) else []
P4=['prog47','prog2','pcph','forest1','forest16']; S='/dev/shm/opus_big/m/'; use=['new16','new1','new1c']+P4; once=[]
if s=='H1': F=[B+'mat/'+f+'.npz' for f in dict.fromkeys(q['file'] for q in rd(B+'out/timing_H1.jsonl') if q['engine']=='canns_cpu')]; assert len(F)==440; step=25; once=['old16','old1']
elif s=='H2': F=json.load(open(B+'out/pick60.json'))['files']; F.sort(key=lambda f:'N2_s2' in f); assert len(F)==60; once=['old16','old1']
elif s[:4]=='pair': F=[B+'mat/rat_gardner/gardner_Q_M1_pure__positive.npz','/dev/shm/canns_m4/pupmats/Q_M1.npz',B+'mat/rat_gardner/gardner_Rday1_M2_pure__positive.npz','/dev/shm/canns_m4/pupmats/Rday1_M2.npz']
elif s[:4]=='size': F=[S+f'g{n}.npz' for n in ((1200,2400,4000,6000,8000,12000) if md==1 else (1200,2400,4000))]
elif s=='big2': F=[S+f'g{n}.npz' for n in (6000,8000,12000)]; use=['new1','prog2','pcph','forest1','forest16']
elif pub: use=['new16','new1','new1m2']+P4; F=[HOME+'FORMAL_PUB_20261222/m/pub/'+f+'.npz' for f in {1:['sphere_3_192','fractal_r_512','dragon_2000','o3_1024','random_distance_450','grid_spheres1_5000','noisy_sphere1_3800','random_euclid10_6000','o3_4096','random_euclid2_12000'],
   2:['sphere_3_192','fractal_r_512','random_distance_175','o3_1024_t1.8','noisy_sphere2_900','grid_spheres2_1680','random_euclid10_1800','o3_4096_t1.4','dragon_2000']}[md]]
if os.environ.get('ARMS'): use=os.environ['ARMS'].split(','); once=[]
if lim: F=F[:lim]; step=min(step,lim)
key=lambda f:'/'.join(f.split('/')[-2:])[:-4]; out=H+('test_' if lim else '')+s+os.environ.get('TAG','')+'.jsonl'; R0=rd(out); done={(q['arm'],q['rep'],q['file']) for q in R0}
dead={q['arm'] for q in R0 if q.get('why')} if size else set(); skip={(q['arm'],q['file']) for q in R0 if q.get('sec',1e9)>slow} if pub else set()
def bars(D,T):
    o=[]
    for a in D: a=np.asarray(a,float).reshape(-1,2); e=~np.isfinite(a[:,1])|(a[:,1]>T*(1+1e-5)); g=a[~e]; g=g[g[:,1]>g[:,0]]; L=np.sort(g[:,1]-g[:,0])[::-1]; o.append([int(len(g)),int(e.sum()),float(L.sum()),L[:3].round(4).tolist()])
    return o
def read(a,o,w):      # the printed bars of a program
    D=[[] for _ in range(md+1)]
    if a=='pcph':
        for l in open(w+'/all_intervals'):
            k=re.match(r'\s*H(\d+)\s*:\s*[\(\[]\s*([^,]+),\s*([^\)\]]+)',l)
            if k: D[int(k[1])].append((float(k[2]),float(k[3])))
    elif a[:4]=='prog':
        for l in open(o): k,x,y=l.split(); D[int(k)].append((float(x),float(y)))
    else:
        d=-1
        for l in open(o):
            if l.startswith('persistence intervals in dim'): d+=1
            elif l.startswith(' ['): x,y=l.strip().lstrip('[').rstrip(')]').split(',')[:2]; D[d].append((float(x),float(y) if y.strip() else np.inf))
    return D
def clean(D,T):       # sorted bars of positive length; what is still open at the threshold is open
    o=[]
    for a in D:
        a=np.asarray(a,float).reshape(-1,2).copy(); a[a[:,1]>T*(1+1e-5),1]=np.inf; a=a[a[:,1]>a[:,0]]; o.append(a[np.lexsort((a[:,1],a[:,0]))])
    return o
def apart(A,Q):       # largest relative difference between two sets of bars; None when their numbers differ
    if any(len(a)!=len(q) or (np.isinf(a[:,1])!=np.isinf(q[:,1])).any() for a,q in zip(A,Q)): return None
    return max([0.]+[float((np.abs(a-q)/np.maximum(np.abs(q),1e-30))[np.isfinite(a)&np.isfinite(q)].max(initial=0.)) for a,q in zip(A,Q) if len(a)])
print(s,len(F),'matrices',use,once,'reps',reps,time.strftime('%m-%d %H:%M'),flush=True); W=tempfile.mkdtemp(prefix='formal_new_',dir='/dev/shm')
def python(a,w,r):
    py,th,p,co=PY[a]; tmp=W+'/part'; os.path.exists(tmp) and os.remove(tmp); env=dict(os.environ,CUDA_VISIBLE_DEVICES='',RAYON_NUM_THREADS=str(th),OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',PHP=str(p),COC=str(co)); why={}
    q=subprocess.Popen(['/bin/bash','-c',f'ulimit -v {int(mem/1e3)}; exec "$@"','x',py,'-W','ignore',H+'child_py.py','canns',str(md),tmp,str(r)]+w,env=env,stdout=subprocess.DEVNULL,stderr=subprocess.PIPE,text=True,start_new_session=True)
    try:
        err=q.communicate(timeout=cap*len(w) if step==1 else 3600)[1]
        if q.returncode: why={key(w[0]):f'failed {q.returncode}: '+err[-200:]}
    except subprocess.TimeoutExpired: os.killpg(q.pid,9); q.wait(); why={key(w[0]):'timeout'}
    return rd(tmp),why,[]
def program(a,w,r):
    R=[]; why={}; texts=[]
    for f in w:
        b,t,n=J[f]; o,e=W+'/o'+a+os.path.basename(b),W+'/e'; d=W+'/d'; os.makedirs(d,exist_ok=True)
        q=subprocess.run([H+'runone',str(cap),str(int(mem)),o,e]+prog(a,b,t,md),capture_output=True,text=True,cwd=d); sec,kb,cpu,st=q.stdout.split()
        if st!='0': why[key(f)]='timeout' if st=='timeout' else f'status {st}: '+open(e).read()[-200:]; continue
        if a=='pcph': x=W+'/x'+os.path.basename(b); os.makedirs(x,exist_ok=True); os.replace(d+'/all_intervals',x+'/all_intervals')
        else: x=None
        R.append(dict(engine=a,maxdim=md,rep=r,file=key(f),n=n,sec=float(sec),rss_gb=int(kb)/1e6,cpu=float(cpu))); texts.append((f,o,x))
    return R,why,texts
try:
    for r in range(reps):
        for i in range(0,len(F),step):
            b=F[i:i+step]; k=(r+i//step)%len(use); u=use[k:]+use[:k]+(once if r==0 else []); fresh=(i//step)%5==0; J={}; full={}
            if all((a,r,key(f)) in done or a in dead or (a,key(f)) in skip for a in u for f in b): continue
            if any(a in P4 for a in u):
                for j,f in enumerate(b): z=np.load(f); d=z['d'].astype(np.float64); T=float(z['thresh']); I=np.tril_indices(len(d),-1); v=d[I]; c=np.where(np.isfinite(v)&(v<=T),v,2*T+1).astype('<f4'); c.tofile(W+f'/m{j}.bin'); J[f]=(W+f'/m{j}.bin',repr(float(np.float32(T))),len(d)); del z,d,I,v,c
            for a in u:
                w=[f for f in b if (a,r,key(f)) not in done and (a,key(f)) not in skip]
                if not w or a in dead: continue
                for go in range(4):
                    if (fresh or go) and not lim: quiet(1.,40.,None,f'before {a}'); fresh=False
                    s0,t0=_stat(),time.time(); c0=resource.getrusage(resource.RUSAGE_CHILDREN); R,why,texts=(python if a in PY else program)(a,w,r); c1=resource.getrusage(resource.RUSAGE_CHILDREN)
                    oth=((_stat()-s0)/HZ-(c1.ru_utime+c1.ru_stime-c0.ru_utime-c0.ru_stime))/max(time.time()-t0,.05)
                    if why or lim or oth<1. or go==3: break
                    print('REPEAT',a,key(w[0]),f'others used {oth:.1f} cores',flush=True)
                for q,(f,o,x) in zip(R,texts):
                    T=float(np.load(f)['thresh']); D=read(a,o,x); q['bars']=bars(D,T)
                    if r==0: full.setdefault(f,{})[a]=clean(D,T)
                for f,o,x in texts: os.remove(o); x and shutil.rmtree(x)
                for f,y in why.items():
                    print('LOST',a,f,y,flush=True); size and dead.add(a); pub and skip.add((a,f)); R.append(dict(maxdim=md,rep=r,file=f,why=y,timeout=cap if y=='timeout' else None))
                if pub: skip|={(a,q['file']) for q in R if q.get('sec',1e9)>slow}
                open(out,'a').write(''.join(json.dumps(dict(q,arm=a,others_cores=round(oth,2),repeats=go))+'\n' for q in R))
            for f,A in full.items():      # bar by bar against our own program with modulus 2
                if 'prog2' in A: open(out.replace('.jsonl','_bars.jsonl'),'a').write(json.dumps(dict(file=key(f),maxdim=md,numbers=[len(x) for x in A['prog2']],apart={a:apart(A[a],A['prog2']) for a in A if a!='prog2'}))+'\n')
        print(s,'rep',r,'done',time.strftime('%H:%M'),flush=True)
finally: shutil.rmtree(W)
