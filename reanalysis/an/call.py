import sys, pyrodigal, pathlib, concurrent.futures as cf
from Bio import SeqIO
G=pathlib.Path(sys.argv[1]); O=pathlib.Path(sys.argv[2]); O.mkdir(exist_ok=True)
def run(f):
    acc=f.stem
    recs=list(SeqIO.parse(f,'fasta'))
    gf=pyrodigal.GeneFinder(meta=False, closed=True, mask=True)
    gf.train(*[bytes(r.seq) for r in recs], translation_table=11)
    n=0
    with open(O/f'{acc}.faa','w') as fa, open(O/f'{acc}.ffn','w') as fn:
        for r in recs:
            for i,g in enumerate(gf.find_genes(bytes(r.seq))):
                n+=1; gid=f'{acc}|{r.id}|{g.begin}-{g.end}|{g.strand}'
                fa.write(f'>{gid}\n{g.translate(translation_table=11).rstrip("*")}\n')
                fn.write(f'>{gid}\n{g.sequence()}\n')
    return acc,n
if __name__=='__main__':
  with cf.ProcessPoolExecutor(10) as ex:
    for acc,n in ex.map(run, sorted(G.glob('*.fna'))): print(acc,n)
