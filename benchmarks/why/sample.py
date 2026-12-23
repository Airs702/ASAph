# where the time goes, seen by the same sampling clock (prof.so) in every program.   usage: sample.py LIST.json SET REPS OUT.json ARMS.json CORE [LANE LANES]
# ARMS.json: name -> [environment, command], the first word of the command is a program with line tables (-g1)
# OUT: for each program the seconds under the clock, the number of samples, and how many fell on each chain of functions (innermost first, inlined ones too)
import sys,os,json,subprocess,tempfile,shutil,collections
L,s,reps,out,arms,core=sys.argv[1:7]; lane,lanes=map(int,sys.argv[7:9]) if len(sys.argv)>8 else (0,1); A=json.load(open(arms)); A.pop('max',0); A.pop('limit',0); H=os.path.dirname(os.path.abspath(__file__))+'/'; F=json.load(open(L))[s][lane::lanes]; W=tempfile.mkdtemp(prefix='asaph_sample_',dir='/dev/shm')
C={a:collections.Counter() for a in A}; S={a:0. for a in A}; per={a:{} for a in A}
for r in range(int(reps)):
    for i,(key,b,t,n) in enumerate(F):
        names=list(A); k=(r+i)%len(names)
        for a in names[k:]+names[:k]:
            env,cmd=A[a]; d=W+'/d'; shutil.rmtree(d,ignore_errors=True); os.makedirs(d)
            q=subprocess.run(['taskset','-c',core]+[c.format(b=b,t=t) for c in cmd],cwd=d,stdout=subprocess.DEVNULL,stderr=subprocess.DEVNULL,env=dict(os.environ,LD_PRELOAD=H+'prof.so',PROF_OUT=W+'/s.txt',PROF_US='100',RAYON_NUM_THREADS='1',**env))
            assert q.returncode==0,(a,key,q.returncode)
            l=open(W+'/s.txt').read().split('\n'); sec,m=l[0].split(); S[a]+=float(sec); per[a][key]=per[a].get(key,0)+float(sec)
            for x in l[1:]:
                if x: C[a][x]+=1
R={}
for a in A:
    prog=A[a][1][0]; off=[x.split()[1] for x in C[a] if x.startswith('program ')]; chain={}
    for z in range(0,len(off),2000):
        o=subprocess.run(['addr2line','-a','-f','-i','-C','-e',prog]+['0x'+x for x in off[z:z+2000]],capture_output=True,text=True).stdout.split('\n'); cur=None; j=0
        while j<len(o):
            if o[j].startswith('0x'): cur=format(int(o[j],16),'x'); chain[cur]=[]; j+=1
            elif o[j] and cur: chain[cur].append(o[j]+' @ '+o[j+1].split('/')[-1].split(' ')[0]); j+=2
            else: j+=1
    D=collections.Counter()
    for x,k in C[a].items():
        f,p=x.rsplit(' ',1); D[' < '.join(chain.get(p,['?'])) if f=='program' else '['+f.split('/')[-1]+']']+=k
    R[a]=dict(seconds=S[a],runs=len(F)*int(reps),samples=sum(C[a].values()),chains=D.most_common(),per=per[a])
json.dump(R,open(out,'w'),indent=0); shutil.rmtree(W); print('done',s,{a:(round(R[a]['seconds'],2),R[a]['samples']) for a in R})
