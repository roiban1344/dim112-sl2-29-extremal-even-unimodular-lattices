"""Compare a replay (out/ of run.sh) with the records: the last line of every job log, and the SHA-256 of the
regenerated shells and norm-7 stages. A job that failed and was repeated is read from out/retry/. Differences are listed;
the exit status is 1 if there are any (the numbers of tested pairs of the norm-8 searches depend on the version of LAPACK,
see README.md; such lines have to be judged by hand). Run from L112.15-search: python3 replay/compare.py"""
import os,re,glob,csv,sys
HERE=os.path.dirname(os.path.abspath(__file__)); ROOT=os.path.dirname(HERE)
P=os.path.join(ROOT,'out'); X=os.path.join(ROOT,'search'); O=os.path.join(ROOT,'..','classification','certificates','L112.15')
rec={os.path.basename(f)[:-4]:f for f in glob.glob(O+'/records/*.txt')+glob.glob(ROOT+'/logs/*.log')}
norm=lambda s: re.sub(r'(elapsed|seconds|secs?|time)[ =:]*[0-9.]+s?','\\1 T',s).strip()
st={l.split('\t')[0]:l.split('\t')[1:] for l in open(P+'/logs/status.tsv').read().splitlines()}
where={n:'logs' for n in st}
if os.path.exists(P+'/retry/status.tsv'):
    for l in open(P+'/retry/status.tsv').read().splitlines():
        n,*r=l.split('\t'); st[n]=r; where[n]='retry'
same=diff=none=0; nonrec=[]
failed=[n for n,r in st.items() if r[0]!='0']; print('jobs',len(st),'failed',failed)
for name,(code,t) in sorted(st.items()):
    base=re.sub(r'^Q8-','',name)
    lines=[l for l in open(f'{P}/{where[name]}/{name}.log',errors='replace').read().splitlines() if l.strip()]
    if base in rec:
        r=[l for l in open(rec[base],errors='replace').read().splitlines() if l.strip()]
        a,b=norm(lines[-1]),norm(r[-1])
        if a==b: same+=1
        else: diff+=1; print('DIFF',name,'\n  new:',lines[-1][:200],'\n  rec:',r[-1][:200])
    else: none+=1; nonrec.append((name,lines[-1][:160] if lines else ''))
print('same last line',same,'differ',diff,'no recorded log',none)
import collections
for n,l in nonrec:
    if not n.startswith('seven-src'): print('  ',n,'|',l)
print('seven-src last lines:',collections.Counter(re.sub(r'[0-9a-f]{64}|\d+','#',l) for n,l in nonrec if n.startswith('seven-src')).most_common(3))
H={}
for l in open(P+'/files.sha256') if os.path.exists(P+'/files.sha256') else []:
    h,f=l.split(); H[f]=h
ex={f"involutive-neighbors/signed-seven-export-{r['sign']}-stage{r['stage']}.npy":r['sha256'] for r in csv.DictReader(open(X+'/signed-seven-stages.tsv'),delimiter='\t')}
sd={r[0]:r[-1] for r in csv.reader(open(X+'/shell-data.tsv'),delimiter='\t') if r and r[0].startswith('involutive')}
wrong=0
for f,h in list(ex.items())+list(sd.items()):
    wrong+=H.get(f)!=h
    print('HASH', 'ok ' if H.get(f)==h else ('MISSING' if f not in H else 'DIFF'), f)
sys.exit(1 if diff or failed or wrong else 0)
