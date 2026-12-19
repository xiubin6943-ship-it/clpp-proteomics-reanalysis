import json,collections,re
bg=json.load(open('pp_background.json'))
union=set(bg['union_loci']); uacc=set(bg['union_accessions'])
rows=[l.rstrip('\n').split('\t') for l in open('mmc4_proteomics.tsv')][1:]
hdr=[l.rstrip('\n').split('\t') for l in open('mmc4_proteomics.tsv')][0]
cands=[]
for r in rows:
    d=dict(zip(hdr,r)); cands.append(d)
print('n cands',len(cands))
def ident(d):
    return d['primary_locus_tag'] or d['gene_symbol']
A=sum(1 for d in cands if ident(d) in union)
B=sum(1 for d in cands if d['primary_locus_tag'] in union)
C=sum(1 for d in cands if d['gene_symbol'] in union)
D=sum(1 for d in cands if d['uniprot_accession'] in uacc)
print('ident(locus or symbol) in union:',A)
print('locus tag in union:',B)
print('symbol in union:',C)
print('accession in union accessions:',D)
unmapped=[d for d in cands if d['crosswalk_match_basis']=='unmapped']
print('unmapped:',len(unmapped))
nom=[d for d in cands if d['crosswalk_match_basis']!='unmapped']
print('nominal (excl unmapped):',len(nom))
for name,sel in (('nominal',nom),('all',cands)):
    print(name,'ident in union',sum(1 for d in sel if ident(d) in union),'locus in union',sum(1 for d in sel if d['primary_locus_tag'] in union))
