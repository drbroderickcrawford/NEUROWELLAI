import json, math, random, urllib.request
from collections import Counter, defaultdict
import numpy as np
SEED=2027
def primes_up_to(n):
    s=np.ones(n+1,bool); s[:2]=False
    for k in range(2,int(math.sqrt(n))+1):
        if s[k]: s[k*k::k]=False
    return np.flatnonzero(s)
def encode(seq):
    m={'A':1.,'G':1.,'C':-1.,'T':-1.}
    return np.array([m[b] for b in seq])
def revcomp(seq):
    c=str.maketrans('ACGT','TGCA'); return seq.translate(c)[::-1]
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
    return None
def prime_mean_offset(x,offset=0):
    # positions i (1-based in window) such that i+offset is prime
    p=primes_up_to(len(x)+offset); p=p[p>offset]-offset-1
    return float(x[p].mean()), len(p)
def analyze(seq,n_shuffle=500):
    x=encode(seq); obs,k=prime_mean_offset(x)
    pidx=primes_up_to(len(x))-1; null=[]
    for i in range(n_shuffle):
        sh=dinuc_shuffle(seq,SEED+i)
        if sh: null.append(float(encode(sh)[pidx].mean()))
    null=np.array(null); sd=null.std(ddof=1)
    p=float((1+np.sum(np.abs(null-null.mean())>=abs(obs-null.mean())))/(len(null)+1))
    return {"length":len(seq),"GC":round((seq.count('G')+seq.count('C'))/len(seq),4),
      "prime_mean":round(obs,5),"null_mean":round(float(null.mean()),5),"null_sd":round(float(sd),5),
      "effect_z":round(float((obs-null.mean())/sd),3),
      "ci95_null":[round(float(np.percentile(null,2.5)),5),round(float(np.percentile(null,97.5)),5)],
      "p_dinuc":round(p,4),"n_shuffle":len(null),
      "origin_shift_prime_means":{str(o):round(prime_mean_offset(x,o)[0],5) for o in [0,1,2,10,100,1000,10000]}}
def fetch(url):
    req=urllib.request.Request(url,headers={'Content-Type':'application/json'})
    return urllib.request.urlopen(req,timeout=60).read().decode()
genes=["TP53","EGFR","PTEN","IDH1","ATRX","H3-3A","BRAF","NF1","CDKN2A","TERT"]
results=[]
for g in genes:
    try:
        info=json.loads(fetch(f"https://rest.ensembl.org/lookup/symbol/homo_sapiens/{g}?content-type=application/json"))
        chrom,start,end,strand=info['seq_region_name'],info['start'],info['end'],info['strand']
        mid=(start+end)//2; lo,hi=mid-10000,mid+9999
        fa=fetch(f"https://rest.ensembl.org/sequence/region/human/{chrom}:{lo}..{hi}:1?content-type=text/x-fasta")
        seq=''.join(l.strip() for l in fa.splitlines() if not l.startswith('>')).upper()
        seq=''.join(c for c in seq if c in 'ACGT')
        # GC-matched control: same chromosome, 500kb away, accept if GC within 0.02 else try offsets
        ctrl=None
        for delta in [500000,1000000,-500000,2000000,-1000000]:
            clo,chi=lo+delta,hi+delta
            if clo<1: continue
            fa2=fetch(f"https://rest.ensembl.org/sequence/region/human/{chrom}:{clo}..{chi}:1?content-type=text/x-fasta")
            s2=''.join(c for c in ''.join(l.strip() for l in fa2.splitlines() if not l.startswith('>')).upper() if c in 'ACGT')
            if abs((s2.count('G')+s2.count('C'))/len(s2)-(seq.count('G')+seq.count('C'))/len(seq))<0.02:
                ctrl=(clo,chi,s2); break
        entry={"gene":g,"chrom":chrom,"window":[lo,hi],"forward":analyze(seq),"revcomp":analyze(revcomp(seq))}
        if ctrl: entry["gc_matched_control"]={"window":[ctrl[0],ctrl[1]],**analyze(ctrl[2])}
        results.append(entry); print(g,"done",entry["forward"]["p_dinuc"],entry["revcomp"]["p_dinuc"],flush=True)
    except Exception as e:
        results.append({"gene":g,"error":str(e)}); print(g,"ERR",e,flush=True)
# BH correction across forward tests
ps=[r["forward"]["p_dinuc"] for r in results if "forward" in r]
order=np.argsort(ps); m=len(ps); q=[0]*m; prev=1
for rank,i in enumerate(reversed(order)):
    val=ps[i]*m/(m-rank); prev=min(prev,val); q[i]=round(prev,4)
j=0
for r in results:
    if "forward" in r: r["forward"]["q_BH"]=q[j]; j+=1
json.dump(results,open("pilot02_results.json","w"),indent=2)
print(json.dumps(results,indent=2))
