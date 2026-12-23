# usage: per_matrix.py FOLDER TAG OUT.csv [NAMES.json]   one line per matrix and set: medians of seconds and MB per program; the MB of the calls from Python come from memory_python.jsonl
import sys,json,os,csv,collections
from statistics import median
D,TAG,OUT=sys.argv[1]+'/',sys.argv[2],sys.argv[3]
ARMS=('prog47','prog2','pcph','forest1','forest16','new1','new1c')
HEAD=('asaph_47','asaph_2','pcph','ripser_forest','ripser_forest_16_threads','asaph_python_47','asaph_python_47_cocycles')
SETS=dict(H2=(2,'main'),H1=(1,'main'),size2=(2,'more points'),big2=(2,'more points'),size1=(1,'more points'),pair2=(2,'two ways'),pair1=(1,'two ways'),pub2=(2,'public'),pub1=(1,'public'))
hidden=json.load(open(sys.argv[4])) if len(sys.argv)>4 else {}      # names of recordings that are not published -> neutral ones
def name(f):
    f=hidden.get(f,f); a,b=f.split('/')
    return {'m':'grid_cells/','pub':'public/','pupmats':'grid_cells_euclidean/'}.get(a,a+'/')+b
own={(q['set'],q['arm'],q['file']):q['rss_gb']*1e3 for q in map(json.loads,open(D+'memory_python.jsonl'))}
with open(OUT,'w',newline='') as g:
    w=csv.writer(g); w.writerow(['dimension','set','matrix','points']+[h+'_s' for h in HEAD]+[h+'_mb' for h in HEAD])
    for s in SETS:
        c={}; n={}
        for t in ('',TAG):
            p=D+s+t+'.jsonl'; f=collections.defaultdict(list)
            if not os.path.exists(p): continue
            for q in map(json.loads,open(p)):
                if 'sec' in q: f[q['arm'],q['file']].append((q['sec'],q['rss_gb']*1e3)); n[q['file']]=q['n']
            c.update({k:tuple(median(x) for x in zip(*v)) for k,v in f.items()})
        for a,k in c:
            if a in('new1','new1c'): c[a,k]=c[a,k][0],own[s,a,k]
        for k in n: w.writerow([*SETS[s],name(k),n[k]]+[f'{c[a,k][0]:.4g}' if (a,k) in c else '' for a in ARMS]+[f'{c[a,k][1]:.0f}' if (a,k) in c else '' for a in ARMS])
