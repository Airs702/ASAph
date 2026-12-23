"""Safe parallel map and quiet-machine gates. Added 2026-12-16 21:55 after a worker was killed by the kernel and multiprocessing.Pool waited for it for four hours."""
import os,time,json,subprocess,collections,multiprocessing as mp; from multiprocessing.connection import wait
def avail(): return int(next(l for l in open('/proc/meminfo') if l.startswith('MemAvailable')).split()[1])/1e6
def _stat(): v=list(map(int,open('/proc/stat').readline().split()[1:9])); return sum(v)-v[3]-v[4]
HZ=os.sysconf('SC_CLK_TCK')
def busy(s=3): a=_stat(); time.sleep(s); return (_stat()-a)/HZ/s            # cores in use by everybody
def gpu():
    r=subprocess.run(['nvidia-smi','--id=0','--query-gpu=memory.used,utilization.gpu','--format=csv,noheader,nounits'],capture_output=True,text=True).stdout.split(','); return float(r[0])/1e3,float(r[1])
def quiet(cores,gb,g=None,msg=''):
    """wait until everybody together uses < cores CPU cores, at least gb GB of memory are free and (if asked) GPU 0 holds < g GB; three readings in a row"""
    n=0; said=0; hold=os.path.expanduser('~/ASA_agent/BENCH_20261216/logs/hold')      # hold: the thread-scaling runs (prof.sh) still need the machine to themselves
    while os.path.exists(hold): time.sleep(5)
    while n<3:
        b,a=busy(),avail(); ok=b<cores and a>gb and (g is None or (gpu()[0]<g and gpu()[1]<5)); n=n+1 if ok else 0
        if not ok:
            if time.time()-said>1800: print(time.strftime('%H:%M'),'waiting for a quiet server',msg,f'{b:.1f} cores busy, {a:.0f} GB free',flush=True); said=time.time()
            time.sleep(30)
def _work(c,f,init):
    if init: init()
    while True:
        try: a=c.recv()
        except EOFError: return
        if a is None: return
        c.send(f(a))
def rss(pid):
    try: return int(open(f'/proc/{pid}/statm').read().split()[1])*4096/1e9
    except Exception: return 0.
def pmap(f,J,workers,init=None,recycle=12,limit=3*3600,low=20.,floor=8.):
    """yields (job,result) in order of completion; result is None when the worker died (or ran over `limit` seconds) twice. The second try runs alone, after everything else.
    no new job starts while less than `low` GB is free; below `floor` GB the largest own worker is stopped, so that nobody else's program is killed."""
    X=mp.get_context('spawn'); main=collections.deque(J); late=collections.deque(); W=[]; tried=set()
    def new(): p,c=X.Pipe(); q=X.Process(target=_work,args=(c,f,init),daemon=True); q.start(); c.close(); return dict(q=q,p=p,j=None,n=0,t=0.)
    def drop(w,why):
        j=w['j']; w['q'].kill(); w['q'].join(); w['p'].close(); W.remove(w); k=repr(j); print(time.strftime('%H:%M'),'worker lost:',why,k[:160],'-> second try later' if k not in tried else '-> given up',flush=True)
        if k in tried: return j
        tried.add(k); late.append(j)
    while main or late or any(w['j'] is not None for w in W):
        act=sum(w['j'] is not None for w in W); src,cap=(main,workers) if main else (late,1)
        while src and act<cap and (act==0 or avail()>low) and (main or act==0):
            w=next((w for w in W if w['j'] is None),None)
            if w is None: w=new(); W.append(w)
            w['j']=src.popleft(); w['t']=time.time(); w['p'].send(w['j']); act+=1
            if len(W)<=cap and act<cap and avail()<low+10: time.sleep(2)
        for c in wait([w['p'] for w in W if w['j'] is not None],timeout=5):
            w=next(w for w in W if w['p'] is c); j=w['j']
            try: r=c.recv()
            except (EOFError,ConnectionResetError): w['q'].join(5); g=drop(w,f"exit code {w['q'].exitcode}"); g is not None and (yield g,None); continue
            w['j']=None; w['n']+=1; yield j,r
            if w['n']>=recycle: w['p'].send(None); w['q'].join(); w['p'].close(); W.remove(w)
        for w in list(W):
            if w['j'] is not None and time.time()-w['t']>limit: g=drop(w,f'over {limit} s'); g is not None and (yield g,None)
        A=[w for w in W if w['j'] is not None]
        if A and avail()<floor: w=max(A,key=lambda w:rss(w['q'].pid)); m=rss(w['q'].pid); g=drop(w,f'server short of memory, this one held {m:.1f} GB'); g is not None and (yield g,None)
    for w in W: w['p'].send(None)
