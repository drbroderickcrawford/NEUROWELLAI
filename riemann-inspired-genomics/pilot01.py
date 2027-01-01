import math, json, random
from collections import Counter, defaultdict
import numpy as np

SEED=2027
rng=np.random.default_rng(SEED)

def primes_up_to(n):
    s=np.ones(n+1,bool); s[:2]=False
    for k in range(2,int(math.sqrt(n))+1):
        if s[k]: s[k*k::k]=False
    return np.flatnonzero(s)

def encode(seq):
    m={'A':1.,'G':1.,'C':-1.,'T':-1.}
    return np.array([m[b] for b in seq])

def prime_test(x,iters=5000,seed=SEED):
    r=np.random.default_rng(seed); p=primes_up_to(len(x))-1
    obs=float(x[p].mean()); null=np.array([x[r.choice(len(x),len(p),replace=False)].mean() for _ in range(iters)])
    return obs,float(null.mean()),float(null.std(ddof=1)),float((1+np.sum(np.abs(null)>=abs(obs)))/(iters+1))

def dinuc_shuffle(seq,seed):
    # Eulerian trail preserving dinucleotide counts (Altschul-Erikson style, retry on failure)
    r=random.Random(seed)
    for attempt in range(200):
        adj=defaultdict(list)
        for a,b in zip(seq,seq[1:]): adj[a].append(b)
        for k in adj: r.shuffle(adj[k])
        stack=[seq[0]]; path=[]
        adj={k:list(v) for k,v in adj.items()}
        while stack:
            v=stack[-1]
            if adj.get(v): stack.append(adj[v].pop())
            else: path.append(stack.pop())
        out=''.join(reversed(path))
        if len(out)==len(seq) and out[0]==seq[0] and out[-1]==seq[-1]:
            # verify dinuc counts
            if Counter(zip(out,out[1:]))==Counter(zip(seq,seq[1:])): return out
    return None

def analyze(name,seq):
    x=encode(seq); obs,nm,nsd,p=prime_test(x)
    # dinucleotide-preserving null distribution of prime mean
    pidx=primes_up_to(len(x))-1; null=[]
    for i in range(200):
        sh=dinuc_shuffle(seq,SEED+i)
        if sh: null.append(float(encode(sh)[pidx].mean()))
    null=np.array(null)
    p_dinuc=float((1+np.sum(np.abs(null)>=abs(obs)))/(len(null)+1)) if len(null) else None
    # spectral: top period
    y=x-x.mean(); power=np.abs(np.fft.rfft(y))**2; freq=np.fft.rfftfreq(len(y))
    top=int(np.argmax(power[1:])+1)
    return {"dataset":name,"length":len(seq),"GC":round((seq.count('G')+seq.count('C'))/len(seq),4),
      "prime_mean":round(obs,5),"random_null_mean":round(nm,5),"random_null_sd":round(nsd,5),
      "p_vs_random_positions":round(p,4),"dinuc_null_n":len(null),
      "dinuc_null_mean":round(float(null.mean()),5) if len(null) else None,
      "dinuc_null_sd":round(float(null.std(ddof=1)),5) if len(null)>1 else None,
      "p_vs_dinuc_shuffle":round(p_dinuc,4) if p_dinuc else None,
      "top_spectral_period_bases":round(float(1/freq[top]),2) if freq[top]>0 else None}

results=[]
# Synthetic control
syn=''.join(rng.choice(list("ACGT"),size=20000,p=[.29,.21,.21,.29]))
results.append(analyze("synthetic_iid",syn))
# Synthetic with planted prime-position signal (positive control)
arr=list(syn)
for pos in primes_up_to(len(arr)):
    if rng.random()<0.7: arr[pos-1]=rng.choice(list("AG"))
results.append(analyze("synthetic_planted_prime_signal",''.join(arr)))

import urllib.request, sys
try:
    url="https://rest.genome.ucsc.edu/getData/sequence?genome=hg38;chrom=chr17;start=7668401;end=7687550"
    data=json.loads(urllib.request.urlopen(url,timeout=30).read())
    seq=''.join(c for c in data['dna'].upper() if c in "ACGT")
    results.append(analyze("hg38_chr17_TP53_region",seq))
    open("hg38_chr17_TP53.txt","w").write(seq)
except Exception as e:
    results.append({"dataset":"hg38_fetch_failed","error":str(e)})

print(json.dumps(results,indent=2))
json.dump(results,open("pilot01_results.json","w"),indent=2)
