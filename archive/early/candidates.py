import csv,json,collections,re
bg=json.load(open('pp_background.json'))
union=set(bg['union_loci']); uacc=set(bg['union_accessions'])
acc2loci={}
import glob
for f in glob.glob('pride/*ProteinSummary.txt'):
    for l in open(f,encoding='utf-8',errors='replace').read().split('\n')[1:]:
        if not l.strip(): continue
        c=l.split('\t')
        if c[6].startswith('RRRRR'): continue
        mm=re.search(r'(tr|sp)\|([A-Za-z0-9_.-]+)\|',c[6])
        if not mm: continue
        m=re.search(r'GN=(\S+)',c[7])
        if m: acc2loci.setdefault(mm.group(2),set()).add(m.group(1))
rows=list(csv.DictReader(open('mmc4_proteomics.tsv'),delimiter='\t'))
print('mmc4 rows',len(rows))
cand=[]
for r in rows:
    acc=r['uniprot_accession']; loc=r['primary_locus_tag']; basis=r['crosswalk_match_basis']
    pgo=acc2loci.get(acc,set())
    contained_acc = acc in uacc
    contained_locus_tag = loc in union if loc else False
    contained_ppgn = any(l in union for l in pgo)
    cand.append(dict(acc=acc,loc=loc,basis=basis,name=r['protein_name'],
      contained_acc=contained_acc,contained_locus=contained_locus_tag,contained_ppgn=contained_ppgn,
      pg=sorted(pgo)))
print('contained by accession union:',sum(1 for c in cand if c['contained_acc']))
print('contained by mmc4 locus tag:',sum(1 for c in cand if c['contained_locus']))
print('contained by ProteinPilot GN:',sum(1 for c in cand if c['contained_ppgn']))
print('contained by any:',sum(1 for c in cand if c['contained_acc'] or c['contained_locus'] or c['contained_ppgn']))
print('basis counts:',collections.Counter(c['basis'] for c in cand))
print('empty locus tag:',sum(1 for c in cand if not c['loc']))
json.dump(cand,open('cand_containment.json','w'))
