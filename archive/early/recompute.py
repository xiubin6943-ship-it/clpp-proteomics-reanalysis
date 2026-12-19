import json,collections,sys
sys.path.insert(0,'.')
exec(open('classify3.py').read().split('prod=json.load')[0])
from stats import fisher_two_sided, or_ci, power_fisher
ref=json.load(open('refseq_products.json')); gb=json.load(open('ncbi_products.json'))
bg=json.load(open('pp_background.json')); union=set(bg['union_loci'])
rows=[l.rstrip('\n').split('\t') for l in open('mmc4_proteomics.tsv')]
hdr=rows[0]; cands=[dict(zip(hdr,r)) for r in rows[1:]]
nom=[d for d in cands if d['crosswalk_match_basis']!='unmapped']
def ident(d): return d['primary_locus_tag'] or d['gene_symbol']
contained=[d for d in nom if ident(d) in union]
excluded=[d for d in nom if ident(d) not in union]
print('nominal',len(nom),'contained',len(contained),'excluded',len(excluded))
def cat(d):
    lt=d['primary_locus_tag']
    if not lt: return 'unannotated'
    return catprod(ref.get(lt,''))
cnt_all=collections.Counter(cat(d) for d in nom)
cnt_in =collections.Counter(cat(d) for d in contained)
cnt_out=collections.Counter(cat(d) for d in excluded)
print('all332   ',{k:cnt_all.get(k,0) for k in ['cofactor','envelope','metabolism','proteostasis','infoflow','other','unannotated']})
print('contained',{k:cnt_in.get(k,0)  for k in ['cofactor','envelope','metabolism','proteostasis','infoflow','other','unannotated']})
print('excluded 46',{k:cnt_out.get(k,0) for k in ['cofactor','envelope','metabolism','proteostasis','infoflow','other','unannotated']})
json.dump({'contained':[{ 'acc':d['uniprot_accession'],'loc':d['primary_locus_tag'],'sym':d['gene_symbol'],'cat':cat(d),'name':d['protein_name'],'fc':d['log2FC'],'q':d['q_value']} for d in contained],
           'excluded':[{ 'acc':d['uniprot_accession'],'loc':d['primary_locus_tag'],'sym':d['gene_symbol'],'cat':cat(d),'name':d['protein_name'],'fc':d['log2FC'],'q':d['q_value']} for d in excluded]},
          open('contained_sets.json','w'))
