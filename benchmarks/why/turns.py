# usage: turns.py LIST.json SET REPS OUT.jsonl ARMS.json [LANE LANES CORE]   programs taking turns on the same matrices, each alone on one core.
# ARMS.json: name -> [environment, command with {b} file {t} threshold], in the order of the first turn; "max": {name: points} leaves out larger matrices, "limit": seconds for one run
# one line per run: wall seconds from start to exit, peak memory, the lines a program writes about itself, and whether its bars are those of the first arm
import sys,os,json,re,subprocess,tempfile,shutil
L,s,reps,out,arms=sys.argv[1:6]; reps=int(reps); lane,lanes,core=map(int,sys.argv[6:9]) if len(sys.argv)>8 else (0,1,2)
A=json.load(open(arms)); most=A.pop('max',{}); limit=A.pop('limit',120); H=os.path.dirname(os.path.abspath(__file__))+'/'; F=json.load(open(L))[s][lane::lanes]; W=tempfile.mkdtemp(prefix='asaph_turns_',dir='/dev/shm')
def bars(name,o,w):
    D=[]
    if os.path.exists(w+'/all_intervals'):
        for l in open(w+'/all_intervals'):
            k=re.match(r'\s*H(\d+)\s*:\s*[\(\[]\s*([^,]+),\s*([^\)\]]+)',l)
            if k: D.append((int(k[1]),float(k[2]),float(k[3])))
    else:
        d=-1
        for l in open(o):
            if l.startswith('persistence intervals in dim'): d+=1
            elif l.startswith(' ['): x,y=l.strip().lstrip('[').rstrip(')]').split(',')[:2]; D.append((d,float(x),float(y) if y.strip() else float('inf')))
            elif re.match(r'\d+ \S+ \S+$',l): k,x,y=l.split(); D.append((int(k),float(x),float(y)))
    return D
def same(P,Q,T):
    fix=lambda R: sorted((k,x,float('inf') if y>T*(1+1e-5) else y) for k,x,y in R if y>x)
    P,Q=fix(P),fix(Q)
    return len(P)==len(Q) and all(a[0]==b[0] and abs(a[1]-b[1])<=2e-5*abs(a[1])+1e-30 and (a[2]==b[2] or abs(a[2]-b[2])<=2e-5*abs(a[2])) for a,b in zip(P,Q))
names=list(A); lost=set()
with open(out,'a') as g:
    for r in range(reps):
        for i,(key,b,t,n) in enumerate(F):
            k=(r+i)%len(names); ref=None; hold=[]
            for a in names[k:]+names[:k]:
                if n>most.get(a,1<<30) or (a,key) in lost: continue
                env,cmd=A[a]; d=W+'/d'; shutil.rmtree(d,ignore_errors=True); os.makedirs(d); o,e=W+'/o',W+'/e'
                q=subprocess.run(['taskset','-c',str(core),H+'runone',str(limit),str(int(60e9)),o,e]+[c.format(b=b,t=t) for c in cmd],env=dict(os.environ,RAYON_NUM_THREADS='1',**env),cwd=d,capture_output=True,text=True)
                sec,kb,cpu,st=q.stdout.split(); R=dict(arm=a,rep=r,set=s,file=key,n=n,sec=float(sec),mb=int(kb)/1e3,cpu=float(cpu))
                if st!='0': R['why']=st; lost.add((a,key))
                else:
                    if r==0: hold.append((R,bars(a,o,d)))
                    R['says']=[l.strip() for l in open(e) if re.match('CLOCK|STARSTATS|PASSSTATS|REDSTATS|read ',l)]+[l.strip() for l in open(o) if ' took ' in l or l.startswith(('Skipped','Masked','PHASE','COUNT'))]
                if r or st!='0': g.write(json.dumps(R)+'\n')
            first=next((B for R,B in hold if R['arm']==names[0]),None)
            for R,B in hold: R['same']=first is not None and same(B,first,float(t)); R['bars']=len(B); g.write(json.dumps(R)+'\n')
            g.flush()
shutil.rmtree(W); print('done',s,lane,flush=True)
