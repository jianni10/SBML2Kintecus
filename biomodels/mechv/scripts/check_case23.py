"""check_case23.py WORKFOLDER -- checks every loop that Kintecus prints under Cases 2, 3 and 4, in exact rational arithmetic.
A printed loop is VALID if coefficients exist that (a) sit on exactly the printed reactions, (b) have the printed signs and,
cut to integers, the printed values (Case 2 prints no values), (c) cancel every species exactly, and (d) run all irreversible
reactions in the same direction, at least one of them. For (d) coefficients are cut to integers first, so anything under 1
counts as zero (J. Ianni, 2026-12-26); (c) uses the exact values. Writes check_case23.csv."""
import sys,os,re,csv,glob; from fractions import Fraction as F; from collections import defaultdict,Counter
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); import mechv_indep as M, exact_proof as E
import numpy as np; from scipy.optimize import linprog
def judge(R,P,ent,combo):
    """returns verdict, note"""
    co=re.findall(r'([+-])\(\s*(\d*)\s*\)R(\d+)',combo); val=bool(co)
    if val and len(co)!=len(ent): return 'unread','terms do not match lines'
    L=[x[2] for x in ent]
    if len(set(L))!=len(L) or not L: return 'unread','repeated or no lines'
    V=[E.vec(R[n]) for n in L]; irr=[j for j,n in enumerate(L) if n not in P]; kirr=[j for j,x in enumerate(ent) if not x[3]]
    pairnote='pairing differs' if irr!=kirr else ''
    if not irr and not kirr: return 'INVALID','no irreversible line'
    by=defaultdict(dict)
    for j,v in enumerate(V):
        for s,c in v.items(): by[s][j]=c
    piv=E.rref(by.values()); free=[j for j in range(len(L)) if j not in piv]
    if not free: return 'INVALID','cannot close'
    row=lambda j:{j:F(1)} if j in free else {t:-c for t,c in piv[j].items()}     # x_j in terms of the free coefficients
    rows=[row(j) for j in range(len(L))]
    if any(not r for r in rows): return 'INVALID','a printed reaction cannot take part in any loop on these lines'
    fx={t:i for i,t in enumerate(free)}
    sg=[1 if s=='+' else -1 for s,_,_ in co] if val else None; use=kirr or irr
    def solve(cons):                                       # cons: (row,sign) -> sign*row.x >= 1 ; returns exact point or None
        A=np.zeros((len(cons),len(free)))
        for i,(r,s) in enumerate(cons):
            for t,c in r.items(): A[i,fx[t]]=-s*float(c)
        q=linprog(np.zeros(len(free)),A_ub=A,b_ub=-np.ones(len(cons)),bounds=[(None,None)]*len(free),method='highs')
        if q.status!=0: return None
        for den in (1,10,10**4,10**8):
            z={t:F(float(q.x[i])).limit_denominator(den) for t,i in fx.items()}
            if all(s*sum(c*z[t] for t,c in r.items())>0 for r,s in cons): return [sum(c*z[t] for t,c in r.items()) for r in rows]
        return None
    if not val:
        x=solve([(rows[j],1) for j in use])
        return ('VALID',pairnote) if x is not None else ('INVALID','irreversible lines cannot all run the same way')
    g={sg[j] for j in use if int(co[j][1] or 0)>=1}        # signs after cutting to integers
    if not g: return 'INVALID','every irreversible coefficient is under 1'
    if len(g)==2: return 'INVALID','irreversible lines run both ways by 1 or more'
    if solve([(rows[j],sg[j]) for j in range(len(L))]) is None: return 'INVALID','cannot close with the printed signs'
    # printed values: is there a closing vector with  n <= |x| < n+1 ?
    A=np.zeros((len(L),len(free)))
    for j,r in enumerate(rows):
        for t,c in r.items(): A[j,fx[t]]=sg[j]*float(c)
    n=np.array([float(c or 0) for _,c,_ in co]); q=linprog(np.zeros(len(free)),A_ub=np.vstack([A,-A]),b_ub=np.concatenate([n+1+1e-7,-n+1e-7]),bounds=[(None,None)]*len(free),method='highs')
    return ('VALID',pairnote) if q.status==0 else ('VALID (values differ)','closes with the printed signs, not with the printed values')
def main(w):
    H=os.path.dirname(os.path.abspath(__file__)); skip={r['id'] for r in csv.DictReader(open(os.path.join(H,'..','fractional_stoichiometry_models.csv')))}
    out=[];
    for d in sorted(glob.glob(os.path.join(w,'*'))):
        i=os.path.basename(d)
        if i in skip or not os.path.exists(d+'/view.txt'): continue
        R=M.read_model(d+'/MODEL.DAT'); P=E.pairs(R); S=M.sections(M.ANSI.sub('',open(d+'/view.txt',encoding='latin-1').read()))
        for k in (2,3,4):
            for n,(ent,combo) in enumerate(M.loops_in(S[k]),1): out.append((i,k,n,len(ent),*judge(R,P,ent,combo)))
    csv.writer(open('check_case23.csv','w',newline='')).writerows([('id','case','loop','lines','verdict','note')]+out); return out
if __name__=='__main__':
    out=main(sys.argv[1])
    for k in (2,3,4):
        o=[x for x in out if x[1]==k]; m=defaultdict(list); [m[x[0]].append(x[4]) for x in o]
        print('Case',k,'models',len(m),'loops',len(o),dict(Counter(x[4:6] for x in o)))
        b=[i for i,v in m.items() if not any(t.startswith('VALID') for t in v)]; print('   models with no valid loop',len(b),[i[-4:] for i in b])
