"""Peak memory of ASAph when it is called from Python: every matrix in a process of its own, started by runone (a tiny program), because the peak of a child starts at the peak of whoever starts it.
Memory only; the seconds are not a timing, several processes run side by side.   usage: memory_python.py OUT.jsonl WORKERS
The script as it ran on 2026-12-24; the folders in it are those of that machine."""
import sys,os,json,subprocess,tempfile
from concurrent.futures import ThreadPoolExecutor
A=os.path.expanduser('~/ASA_agent/'); H=A+'FORMAL_R1_20261223/'; PY=A+'EDGEWISE_20261223/venv/bin/python'; B=A+'BENCH_20261216/mat/'
rd=lambda f:[json.loads(l) for l in open(f)] if os.path.exists(f) else []
where={}
def path(f):
    a,b=f.split('/')
    return {'m':'/dev/shm/opus_big/m/','pub':A+'FORMAL_PUB_20261222/m/pub/','pupmats':'/dev/shm/canns_m4/pupmats/'}.get(a,B+a+'/')+b+'.npz'
jobs=[]
for s in ('H2','H1','pair2','pair1','size2','size1','big2','pub2','pub1'):
    seen={}
    for t in ('','_ew'):
        for q in rd(H+s+t+'.jsonl'):
            if q.get('arm') in('new1','new1c') and 'sec' in q: seen[q['arm'],q['file']]=q['n']
    jobs+=[(s,a,f,n) for (a,f),n in seen.items()]
miss=[f for _,_,f,_ in jobs if not os.path.exists(path(f))]; print(len(jobs),'cells, files not found:',len(set(miss)),sorted(set(miss))[:5],flush=True)
jobs.sort(key=lambda j:-j[3])
D=tempfile.mkdtemp(prefix='pymem_',dir='/dev/shm')
def one(k):
    s,a,f,n=jobs[k]; o=f'{D}/{k}'; env=dict(os.environ,CUDA_VISIBLE_DEVICES='',RAYON_NUM_THREADS='1',OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',PHP='47',COC='1' if a=='new1c' else '0')
    r=subprocess.run([H+'runone','300','20000000000',o+'.o',o+'.e',PY,'-W','ignore',H+'child_py.py','canns',s[-1],o+'.j','0',path(f)],capture_output=True,text=True,env=env).stdout.split()
    q=rd(o+'.j'); return dict(set=s,arm=a,file=f,n=n,rss_gb=q[0]['rss_gb'] if q else None,runone_gb=int(r[1])/1e6,status=r[3],bars=q[0]['bars'] if q else None)
with ThreadPoolExecutor(int(sys.argv[2])) as ex, open(sys.argv[1],'w') as g:
    for r in ex.map(one,range(len(jobs))): g.write(json.dumps(r)+'\n')
subprocess.run(['rm','-r',D]); print('done')
