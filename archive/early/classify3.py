import json,collections
KW={
 'proteostasis':['chaperone','heat shock','protease','peptidase','clp','clpx','clpp','atp-dependent','hslu','hslv','lon protease','ftsh','proteasome','foldase','disulfide','groel','groes','dnak','dnaj','grpe','molecular chaperone'],
 'cofactor':['heme','haem','cytochrome','ferredoxin','iron','ferritin','ferric','siderophore','bacterioferritin','nitrate reductase','nitrite reductase','cbb3','oxidase','nitrogenase','molybdopterin','cobalamin','porphyrin','coproporphyrinogen'],
 'envelope':['transport','permease','porin','efflux','abc transporter','transporter','outer membrane','inner membrane','membrane protein','secretion','secretin','lipoprotein','virb','type iv','ompa','omp25','bep'],
 'infoflow':['polymerase','ribosomal','trna','rrna','transcription','translation','sigma factor','repressor','elongation factor','initiation factor','methyltransferase','restriction','crispr','replication','recombinase','helicase','topoisomerase','integase'],
 'metabolism':['synthase','synthetase','dehydrogenase','reductase','kinase','isomerase','lyase','lyases','hydrolase','transferase','oxidoreductase','decarboxylase','aminotransferase','mutase','phosphatase','aldolase'],
}
ORDER=['proteostasis','cofactor','envelope','infoflow','metabolism']
def catprod(p):
    if not p: return 'unannotated'
    pl=p.lower()
    for c in ORDER:
        for k in KW[c]:
            if k in pl: return c
    return 'other'
prod=json.load(open('ncbi_products.json'))
bg=json.load(open('pp_background.json'))['union_loci']
cnt=collections.Counter(catprod(prod.get(l,'')) for l in bg)
decl={'proteostasis':60,'cofactor':47,'envelope':196,'infoflow':171,'metabolism':350,'other':609,'unannotated':769}
print('exact keywords on GenBank multi-domain products:')
for k in decl: print(' ',k,cnt.get(k),decl[k],'MATCH' if cnt.get(k)==decl[k] else 'diff')
