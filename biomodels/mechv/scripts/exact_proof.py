"""exact_proof.py WORKFOLDER -- proves, in exact rational arithmetic, whether each deck has an illegal irreversible loop.
A floating-point LP only SUGGESTS the answer; every answer is then checked with Python Fractions, so a wrong or inexact
solver cannot give a wrong proof (it can only fail to give one).
 no loop: a number w(species) with  w(products)-w(reactants) = 0 on every reversible pair and > 0 on every irreversible line.
          Around any loop the w changes must add to 0, but forward irreversible steps only add positive amounts.
 loop   : whole-number coefficients, >= 0 on irreversible lines and not all zero, whose net reaction is exactly zero.
Writes exact_proof.csv in the current folder."""
import sys,os,csv,glob,time,signal,numpy as np
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); import mechv_indep as M
from fractions import Fraction as F; from math import lcm,gcd
from collections import defaultdict,Counter
from scipy.optimize import linprog; from scipy.sparse import csr_matrix
def pairs(R):
    key=lambda d:tuple(sorted(d.items())); w=defaultdict(list); P={}
    for n in sorted(R):
        a,b=key(R[n]['lhs']),key(R[n]['rhs'])
        if a!=b and w[(b,a)]: m=w[(b,a)].pop(0); P[n]=m; P[m]=n
        else: w[(a,b)].append(n)
    return P
def vec(r):
    v=defaultdict(F)
    for s,c in r['lhs'].items(): v[s]-=F(str(c))
    for s,c in r['rhs'].items(): v[s]+=F(str(c))
    return {s:c for s,c in v.items() if c}
def rref(rows):                                     # sparse exact elimination; {pivot:{other:coef}} with pivot=1
    piv={}; use=defaultdict(set)
    for r in rows:
        r=dict(r)
        for s in [s for s in r if s in piv]:
            f=r.pop(s)
            for t,c in piv[s].items():
                x=r.get(t,0)-f*c
                if x: r[t]=x
                else: r.pop(t,None)
        if not r: continue
        p=min(r,key=lambda s:len(use[s])); f=r.pop(p); r={t:c/f for t,c in r.items()}
        for q in list(use[p]):
            g=piv[q].pop(p)
            for t,c in r.items():
                x=piv[q].get(t,0)-g*c
                if x: piv[q][t]=x; use[t].add(q)
                else: piv[q].pop(t,None); use[t].discard(q)
        use.pop(p,None); piv[p]=r
        for t in r: use[t].add(p)
    return piv
def prove(R):
    P=pairs(R); rev=[a for a in sorted(P) if a<P[a]]; irr=[n for n in sorted(R) if n not in P]
    if not irr: return 'no','no irreversible lines',{}
    V={n:vec(R[n]) for n in irr+rev}; sp=sorted({s for v in V.values() for s in v}); ix={s:i for i,s in enumerate(sp)}
    nul=[n for n in irr if not V[n]]
    if nul: return 'yes','net-zero line',{nul[0]:1}
    cols=irr+rev; I=[ix[s] for n in cols for s in V[n]]; J=[j for j,n in enumerate(cols) for s in V[n]]; D=[float(c) for n in cols for c in V[n].values()]
    nI=len(irr); m=len(sp); S=csr_matrix((D+[1.]*nI,(I+[m]*nI,J+list(range(nI)))),shape=(m+1,len(cols))); b=np.zeros(m+1); b[-1]=1
    r=linprog([1.]*nI+[0.]*len(rev),A_eq=S,b_eq=b,bounds=[(0,None)]*nI+[(None,None)]*len(rev),method='highs-ds')
    if r.status==0:
        for tol in (1e-9,1e-7,1e-11):
            sup=[n for n,x in zip(cols,r.x) if abs(x)>tol]; xs={n:x for n,x in zip(cols,r.x)}
            byS=defaultdict(dict)
            for n in sup:
                for s,c in V[n].items(): byS[s][n]=c
            piv=rref(byS.values()); free=[n for n in sup if n not in piv]
            z={n:F(xs[n]).limit_denominator(10**6) for n in free}; x=dict(z)
            for p,q in piv.items(): x[p]=-sum(c*z[t] for t,c in q.items())
            net=defaultdict(F)
            for n,a in x.items():
                for s,c in V[n].items(): net[s]+=a*c
            if not any(net.values()) and all(x.get(n,0)>=0 for n in irr) and any(x.get(n,0)>0 for n in irr):
                L=lcm(*[a.denominator for a in x.values()]); g=gcd(*[int(a*L) for a in x.values()]); return 'yes','exact loop',{n:int(a*L)//g for n,a in x.items() if a}
        return '?','loop not made exact',{}
    piv=rref([V[n] for n in rev]); free=[s for s in sp if s not in piv]; fx={s:i for i,s in enumerate(free)}; Z=[]
    for n in irr:                                   # w of pivots expressed by w of the free species -> reversible pairs hold exactly
        d=defaultdict(F)
        for s,c in V[n].items():
            if s in piv:
                for t,q in piv[s].items(): d[t]-=c*q
            else: d[s]+=c
        Z.append(d)
    A=csr_matrix(([float(c) for d in Z for c in d.values()],([i for i,d in enumerate(Z) for _ in d],[fx[t] for d in Z for t in d])),shape=(nI,len(free)))
    q=linprog(np.zeros(len(free)),A_ub=-A,b_ub=-np.ones(nI),bounds=[(None,None)]*len(free),method='highs')
    if q.status!=0: return '?',f'dual status {q.status}',{}
    for den in (1,2,10,1000,10**6,10**9):
        w={s:F(float(q.x[i])).limit_denominator(den) for s,i in fx.items()}
        for p,e in piv.items(): w[p]=-sum(c*w[t] for t,c in e.items())
        if all(sum(c*w[s] for s,c in V[n].items())>0 for n in irr) and all(sum(c*w[s] for s,c in V[n].items())==0 for n in rev):
            return 'no','exact weights',w
    return '?','weights not made exact',{}
if __name__=='__main__':
    skip={r['id'] for r in csv.DictReader(open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','fractional_stoichiometry_models.csv')))}
    def al(*_): raise TimeoutError
    signal.signal(signal.SIGALRM,al); out=[]
    for d in sorted(glob.glob(os.path.join(sys.argv[1],'*'))):
        i=os.path.basename(d)
        if i in skip or not os.path.exists(d+'/MODEL.DAT') or (len(sys.argv)>2 and i[-4:] not in sys.argv[2:]): continue
        signal.alarm(60)
        try: a,h,c=prove(M.read_model(d+'/MODEL.DAT'))
        except TimeoutError: a,h,c='?','over 60 s',{}
        signal.alarm(0); out.append((i,a,h))
        if len(sys.argv)>2: print(i,a,h,{k:str(v) for k,v in c.items()})
    if len(sys.argv)==2: csv.writer(open('exact_proof.csv','w',newline='')).writerows([('id','illegal_loop_exists','proof')]+out)
    print(len(out),Counter((a,h) for _,a,h in out)); print([o for o in out if o[1]=='?'])
