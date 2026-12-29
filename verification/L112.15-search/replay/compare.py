"""Compare a replay (out/ of run.sh) with the records: the last line of every job log, and the SHA-256 of the
regenerated shells and norm-7 stages. Run from L112.15-search: python3 replay/compare.py"""
import os,re,glob,csv,sys
HERE=os.path.dirname(os.path.abspath(__file__)); ROOT=os.path.dirname(HERE)
P=os.path.join(ROOT,'out'); X=os.path.join(ROOT,'rank112-finish'); O=os.path.join(ROOT,'..','classification','certificates','L112.15')
rec={}
for f in glob.glob(X+'/**/*.txt',recursive=True)+glob.glob(O+'/records/*.txt'): rec.setdefault(os.path.basename(f),f)
norm=lambda s: re.sub(r'(elapsed|seconds|secs?|time)[ =:]*[0-9.]+s?','\\1 T',s).strip()
st={l.split('\t')[0]:l.split('\t')[1:] for l in open(P+'/logs/status.tsv').read().splitlines()}
same=diff=none=0; nonrec=[]
for name,(code,t) in sorted(st.items()):
    base=re.sub(r'^(Q6|EQ|Q8)-','',name)+'.txt'
    lines=[l for l in open(f'{P}/logs/{name}.log',errors='replace').read().splitlines() if l.strip()]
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
ex={f"involutive-neighbors/signed-seven-export-{r['sign']}-stage{r['stage']}.npy":r['sha256'] for r in csv.DictReader(open(X+'/extremality-audit/signed-seven-stages.tsv'),delimiter='\t')}
sd={r[0]:r[-1] for r in csv.reader(open(X+'/extremality-audit/shell-data.tsv'),delimiter='\t') if r and r[0].startswith('involutive')}
for f,h in list(ex.items())+list(sd.items()):
    print('HASH', 'ok ' if H.get(f)==h else ('MISSING' if f not in H else 'DIFF'), f)
