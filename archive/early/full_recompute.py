import sys,json,math; sys.path.insert(0,'.')
from stats import *
CATS=['cofactor','envelope','metabolism','proteostasis','infoflow','other','unannotated']
BG={'cofactor':47,'envelope':196,'metabolism':350,'proteostasis':60,'infoflow':171,'other':609,'unannotated':769}
TX={'cofactor':60,'envelope':377,'metabolism':544,'proteostasis':86,'infoflow':260,'other':1090,'unannotated':957}
C286={'cofactor':13,'envelope':51,'metabolism':70,'proteostasis':6,'infoflow':12,'other':67,'unannotated':67}
C219={'cofactor':13,'envelope':51,'metabolism':70,'proteostasis':6,'infoflow':12,'other':67,'unannotated':0}
C332={'cofactor':14,'envelope':54,'metabolism':83,'proteostasis':9,'infoflow':19,'other':86,'unannotated':67}
def cond(r0,c0,N,tor,reg,corr=0.5):
    alt=pmf(r0,c0,N,math.log(tor)); tot=sum(alt[a] for a in reg); s=0.0
    for a in reg:
        b=r0-a;c=c0-a;d=N-r0-c0-a
        s+=((a+corr)*(d+corr)/((b+corr)*(c+corr)))*alt[a]
    return s/tot
def block(cand,bg,N):
    n=sum(cand.values()); out={}; ps=[]
    for c in CATS:
        if c not in bg: continue
        k=bg[c]; a=cand[c]
        p=fisher_two_sided(a,n,k,N); o,lo,hi=or_ci(a,k-a,n-a,N-k-n+a)
        reg,mass=rejection_region(n,k,N,0.05)
        regb,massb=rejection_region(n,k,N,0.05/7)
        out[c]=dict(bg=k,cand=a,N=N,n=n,p=p,orr=o,lo=lo,hi=hi,
          power_or2=power_fisher(n,k,N,0.05,2.0,reg), power_or2_bh=power_fisher(n,k,N,0.05/7,2.0,regb),
          cross_enrich=crossing_or(n,k,N,0.05,0.80,1), cross_deplete=crossing_or(n,k,N,0.05,0.80,-1),
          cross_enrich_bh=crossing_or(n,k,N,0.05/7,0.80,1), cross_deplete_bh=crossing_or(n,k,N,0.05/7,0.80,-1),
          power_obs=power_fisher(n,k,N,0.05,o,reg), power_cilo=power_fisher(n,k,N,0.05,lo,reg),
          cond_or=cond(n,k,N,o,reg), mass=mass)
        ps.append((c,p))
    q=bh(ps)
    for c in out: out[c]['q']=q[c]
    return out
res={}
res['proteome_contained286']=block(C286,BG,2202)
res['transcriptome_contained286']=block(C286,TX,3374)
res['annotated_contained219']=block(C219,{k:v for k,v in BG.items() if k!='unannotated'},1433)
res['historical332']=block(C332,BG,2202)
res['historical332_tx']=block(C332,TX,3374)
json.dump(res,open('full_recompute.json','w'),indent=1)
def show(t,blk):
    print('###',t)
    for c in CATS:
        if c not in res[blk]: continue
        r=res[blk][c]
        print(f'{c:12s} bg={r["bg"]:5d} cand={r["cand"]:3d} OR={r["orr"]:.4f} ({r["lo"]:.4f},{r["hi"]:.4f}) P={r["p"]:.6g} q={r["q"]:.6g} pw2={r["power_or2"]:.4f} pw2bh={r["power_or2_bh"]:.4f} cx_e={r["cross_enrich"] or 0:.4f} cx_d={r["cross_deplete"] or 0:.4f} cx_e_bh={r["cross_enrich_bh"] or 0:.4f} pwobs={r["power_obs"]:.4f} pwcilo={r["power_cilo"]:.4f} cond={r["cond_or"]:.4f}')
show('PRIMARY proteome 286 vs 2202','proteome_contained286')
show('PRIMARY transcriptome 286 vs 3374','transcriptome_contained286')
show('ANNOTATION-RESTRICTED 219 vs 1433','annotated_contained219')
show('HISTORICAL 332 vs 2202 (validation)','historical332')
