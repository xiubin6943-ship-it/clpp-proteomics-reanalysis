import gzip,json,collections,re
exec(open('classify3.py').read().split('prod=json.load')[0])
old2new={}; new2prod={}
with gzip.open('ft2308.txt.gz','rt') as f:
    f.readline()
    for l in f:
        c=l.rstrip('\n').split('\t')
        if c[0]=='gene':
            m=re.search(r'old_locus_tag=(BAB[12]_\d+)',l)
            if m and c[16]: old2new[m.group(1)]=c[16]
        elif c[0]=='CDS' and c[16]:
            new2prod.setdefault(c[16],c[13])
ref={k:new2prod.get(v,'') for k,v in old2new.items()}
print('BAB1_/BAB2_ mapped to RefSeq CDS:',len(ref),'with product:',sum(1 for v in ref.values() if v))
json.dump(ref,open('refseq_products.json','w'))
prod_gb=json.load(open('ncbi_products.json'))
bg=json.load(open('pp_background.json'))['union_loci']
annot=[l for l in bg if prod_gb.get(l)]
for src,nm in ((ref,'RefSeq WP'),(prod_gb,'GenBank multi-domain')):
    print(nm,'on 1433:',dict(sorted(collections.Counter(catprod(src.get(l,'')) for l in annot).items())))
    print(nm,'on 2202:',dict(sorted(collections.Counter(catprod(src.get(l,'')) for l in bg).items())))
print('declared {"proteostasis":60,"cofactor":47,"envelope":196,"infoflow":171,"metabolism":350,"other":609,"unannotated":769}')
