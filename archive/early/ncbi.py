import gzip,collections,json,re
prod={}; sym={}
with gzip.open('ftgb.txt.gz','rt') as f:
    hdr=f.readline().rstrip('\n').split('\t')
    for l in f:
        c=l.rstrip('\n').split('\t')
        if c[0]!='CDS': continue
        lt=c[16]; p=c[13]
        if lt: prod.setdefault(lt,p); sym.setdefault(lt,c[14])
print('annotation CDS with locus tag',len(prod),'with product',sum(1 for v in prod.values() if v))
bg=json.load(open('pp_background.json'))['union_loci']
inann=[l for l in bg if l in prod]
print('union',len(bg),'in annotation by locus tag',len(inann))
withprod=[l for l in bg if l in prod and prod[l]]
print('union with product',len(withprod))
notin=[l for l in bg if l not in prod]
print('union entries not in annotation:',len(notin),'examples',notin[:12])
json.dump(prod,open('ncbi_products.json','w'))
