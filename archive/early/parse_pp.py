import re,glob,json,collections,sys
files=sorted(glob.glob('pride/*ProteinSummary.txt'))
runs={}
for fi,f in enumerate(files,1):
    lines=open(f,encoding='utf-8',errors='replace').read().split('\n')
    rows=[l for l in lines[1:] if l.strip()]
    accs=set(); loci=set(); dec=0; nogn=0
    for l in rows:
        c=l.split('\t')
        acc=c[6]; name=c[7]
        if acc.startswith('RRRRR'):
            dec+=1; continue
        m=re.search(r'GN=(\S+)',name)
        if m: loci.add(m.group(1))
        else: nogn+=1
        mm=re.search(r'(tr|sp)\|([A-Za-z0-9_.-]+)\|',acc)
        accs.add(mm.group(2) if mm else acc)
    runs[fi]=dict(rows=len(rows),decoys=dec,n_loci=len(loci),n_accs=len(accs),no_gn=nogn,loci_set=loci,accs_set=accs)
for k,v in sorted(runs.items()):
    print('run',k,'rows',v['rows'],'decoys',v['decoys'],'loci',v['n_loci'],'accs',v['n_accs'],'noGN',v['no_gn'])
print('decoy total',sum(v['decoys'] for v in runs.values()))
ls=[runs[i]['loci_set'] for i in sorted(runs)]; as_=[runs[i]['accs_set'] for i in sorted(runs)]
u=set.union(*ls); inter=set.intersection(*ls); au=set.union(*as_)
print('union loci',len(u),'intersection loci',len(inter),'union accessions',len(au))
json.dump({'union_loci':sorted(u),'intersection_loci':sorted(inter),'union_accessions':sorted(au),
 'run_loci':{str(k):sorted(v['loci_set']) for k,v in runs.items()},
 'run_accs':{str(k):sorted(v['accs_set']) for k,v in runs.items()}},
 open('pp_background.json','w'))
