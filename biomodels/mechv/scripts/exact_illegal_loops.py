"""exact_illegal_loops.py WORKFOLDER -- WORKFOLDER is the --work folder of run_mechv.py (one MODEL.DAT per model).
Writes exact_illegal_loops.csv in the current folder. Uses no Kintecus output."""
# Exact-LP answer for every deck, each way certified: 'yes' -> loop x (residual), 'no' -> dual y with S_j.y=0 (reversible), S_j.y>=1 (irreversible), which proves no loop exists.
import sys,csv,glob,os,numpy as np
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); import mechv_indep as M
from scipy.optimize import linprog; from scipy.sparse import coo_matrix
from collections import defaultdict,Counter
def pairs(R):
    key=lambda d:tuple(sorted(d.items())); w=defaultdict(list); P={}
    for n in sorted(R):
        a,b=key(R[n]['lhs']),key(R[n]['rhs'])
        if a!=b and w[(b,a)]: m=w[(b,a)].pop(0); P[n]=m; P[m]=n
        else: w[(a,b)].append(n)
    return P,w,key
rows=[]
for d in sorted(glob.glob(os.path.join(sys.argv[1],'*'))):
    R=M.read_model(d+'/MODEL.DAT'); P,_,key=pairs(R); fw=[a for a in sorted(P) if a<P[a]]; irr=[n for n in sorted(R) if n not in P]
    # an irreversible line that repeats one direction of a reversible pair (convention: is the extra copy "irreversible"?)
    rs={(key(R[n]['lhs']),key(R[n]['rhs'])) for n in P}; dup=[n for n in irr if (key(R[n]['lhs']),key(R[n]['rhs'])) in rs]
    def run(irr,fw):
        if not irr: return 'no',0.0
        sp={}; I=[];J=[];V=[]
        for j,n in enumerate(irr+fw):
            for side,sg in (('lhs',-1),('rhs',1)):
                for s,c in R[n][side].items(): I.append(sp.setdefault(s,len(sp))); J.append(j); V.append(sg*float(c))
        S=coo_matrix((V,(I,J)),shape=(len(sp),len(irr)+len(fw))).tocsr(); nI=len(irr)
        A=coo_matrix(np.vstack([S.toarray(),[1]*nI+[0]*len(fw)])).tocsr(); b=np.zeros(len(sp)+1); b[-1]=1
        r=linprog(np.zeros(nI+len(fw)),A_eq=A,b_eq=b,bounds=[(0,None)]*nI+[(None,None)]*len(fw),method='highs')
        if r.status==0: return 'yes',float(np.abs(A@r.x-b).max())
        T=S.T.tocsr(); q=linprog(np.zeros(len(sp)),A_ub=-T[:nI],b_ub=-np.ones(nI),A_eq=T[nI:] if fw else None,b_eq=np.zeros(len(fw)) if fw else None,bounds=[(None,None)]*len(sp),method='highs')
        if q.status==0: return 'no',float(max(0,(1-(T[:nI]@q.x)).max(),np.abs(T[nI:]@q.x).max() if fw else 0))
        return f'?{r.status}/{q.status}',''
    a,c=run(irr,fw); a2,c2=(a,c) if not dup else run([n for n in irr if n not in dup],fw)
    rows.append((os.path.basename(d),len(R),len(fw),len(irr),len(dup),a,c,a2))
w=csv.writer(open('exact_illegal_loops.csv','w',newline='')); w.writerow('id lines reversible_pairs irreversible extra_copies_of_reversible illegal_loop_exists certificate_error exists_ignoring_extra_copies'.split()); w.writerows(rows)
print(len(rows),Counter(r[5] for r in rows),'worst certificate error',max(r[6] for r in rows if r[6]!=''),'ignoring extra copies',Counter(r[7] for r in rows))

