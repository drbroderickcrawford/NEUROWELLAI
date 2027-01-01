import json, math, random, urllib.request
from collections import Counter, defaultdict
import numpy as np
SEED=2027; N_SHUFFLE=300
# Primary hypothesis family (predefined): for each of 10 genes x 2 orientations,
# prime-position mean under 3 encodings (purine, GC, and max |z| across 4 channels is secondary)
# + spectral power at period 3 and 10.5 + autocorrelation lag 3. BH across ALL primary tests.
def primes_up_to(n):
    s=np.ones(n+1,bool); s[:2]=False
    for k in range(2,int(math.sqrt(n))+1):
        if s[k]: s[k*k::k]=False
    return np.flatnonzero(s)
def dinuc_shuffle(seq,seed):
    r=random.Random(seed)
    for _ in range(200):
        adj=defaultdict(list)
        for a,b in zip(seq,seq[1:]): adj[a].append(b)
        for k in adj: r.shuffle(adj[k])
        stack=[seq[0]]; path=[]
        while stack:
            v=stack[-1]
            if adj.get(v): stack.append(adj[v].pop())
            else: path.append(stack.pop())
        out=''.join(reversed(path))
        if len(out)==len(seq) and Counter(zip(out,out[1:]))==Counter(zip(seq,seq[1:])): return out
def revcomp(seq): return seq.translate(str.maketrans('ACGT','TGCA'))[::-1]
def features(seq):
    n=len(seq); pidx=primes_up_to(n)-1
    pur=np.array([1. if b in 'AG' else -1. for b in seq])
    gc=np.array([1. if b in 'GC' else -1. for b in seq])
    f={}
    f['prime_purine']=float(pur[pidx].mean())
    f['prime_gc']=float(gc[pidx].mean())
    for base in 'ACGT':
        ch=np.array([1. if b==base else 0. for b in seq])
        f[f'prime_frac_{base}']=float(ch[pidx].mean())
    for name,y in [('purine',pur),('gc',gc)]:
        yc=y-y.mean(); power=np.abs(np.fft.rfft(yc))**2; freq=np.fft.rfftfreq(n)
        total=power[1:].sum()
        for period in [3.0,10.5]:
            idx=np.argmin(np.abs(freq-1/period))
            f[f'spectral_{name}_period{period}']=float(power[idx]/total)
        denom=np.dot(yc,yc)
        for lag in [1,3,10]:
            f[f'autocorr_{name}_lag{lag}']=float(np.dot(yc[:-lag],yc[lag:])/denom)
    # origin-shift prime means (purine), each tested against its own shuffle null below
    for off in [1,10,100,1000]:
        p=primes_up_to(n+off); p=p[p>off]-off-1
        f[f'prime_purine_offset{off}']=float(pur[p].mean())
    return f
def analyze(seq):
    obs=features(seq); null={k:[] for k in obs}
    for i in range(N_SHUFFLE):
        sh=dinuc_shuffle(seq,SEED+i)
        if not sh: continue
        nf=features(sh)
        for k in obs: null[k].append(nf[k])
    out={}
    for k,v in obs.items():
        arr=np.array(null[k]); sd=arr.std(ddof=1)
        out[k]={"value":round(v,6),"null_mean":round(float(arr.mean()),6),"null_sd":round(float(sd),6),
          "z":round(float((v-arr.mean())/sd),3) if sd else 0,
          "p":round(float((1+np.sum(np.abs(arr-arr.mean())>=abs(v-arr.mean())))/(len(arr)+1)),4),
          "null_95_range":[round(float(np.percentile(arr,2.5)),6),round(float(np.percentile(arr,97.5)),6)]}
    return out
def fetch(url):
    req=urllib.request.Request(url,headers={'Content-Type':'application/json'})
    return urllib.request.urlopen(req,timeout=60).read().decode()
genes=["TP53","EGFR","PTEN","IDH1","ATRX","H3-3A","BRAF","NF1","CDKN2A","TERT"]
results=[]
for g in genes:
    info=json.loads(fetch(f"https://rest.ensembl.org/lookup/symbol/homo_sapiens/{g}?content-type=application/json"))
    chrom,start,end=info['seq_region_name'],info['start'],info['end']
    mid=(start+end)//2; lo,hi=mid-10000,mid+9999
    fa=fetch(f"https://rest.ensembl.org/sequence/region/human/{chrom}:{lo}..{hi}:1?content-type=application/json")
    raw=json.loads(fa)['seq'].upper()  # parse JSON properly; Pilot02 stripped wrapper chars, shifting coords
    ambiguous=sum(1 for c in raw if c not in 'ACGT')
    entry={"gene":g,"chrom":chrom,"window":[lo,hi],"raw_length":len(raw),"ambiguous_bases":ambiguous}
    if ambiguous>0:
        entry["status"]="REJECTED: ambiguous bases would compress coordinates"; results.append(entry); print(g,"rejected N=",ambiguous,flush=True); continue
    entry["forward"]=analyze(raw); entry["revcomp"]=analyze(revcomp(raw))
    results.append(entry); print(g,"done",flush=True)
# BH across entire primary family: all features x genes x orientations
tests=[]
for e in results:
    for orient in ['forward','revcomp']:
        if orient in e:
            for feat,d in e[orient].items(): tests.append((e['gene'],orient,feat,d['p']))
ps=np.array([t[3] for t in tests]); order=np.argsort(ps); m=len(ps); q=np.empty(m); prev=1
for rank,i in enumerate(reversed(order)):
    prev=min(prev,ps[i]*m/(m-rank)); q[i]=prev
for (g,o,f,p),qq in zip(tests,q):
    for e in results:
        if e['gene']==g: e[o][f]['q_BH_all_tests']=round(float(qq),4)
summary={"n_primary_tests":int(m),"min_p":float(ps.min()),"n_p_lt_0.05":int((ps<0.05).sum()),
 "expected_false_positives_at_0.05":round(m*0.05,1),"n_q_lt_0.05":int((q<0.05).sum())}
json.dump({"summary":summary,"results":results},open("pilot03_results.json","w"),indent=2)
print(json.dumps(summary,indent=2))
# top 10 by p
for t,qq in sorted(zip(tests,q),key=lambda x:x[0][3])[:10]: print(t,"q=",round(float(qq),3))
