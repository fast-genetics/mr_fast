"""Build data and calls from pinned public and simulated summary statistics."""
import csv
import os
import random
import subprocess
import sys
from pathlib import Path

rng = random.Random(718319)
root = Path('in')
root.mkdir(exist_ok=True)
source = Path(sys.argv[1]) / 'inst/extdata'
sim = Path(sys.argv[2]).resolve()
subprocess.run([sys.executable, str(sim), '--n', '349', '--m', '221', '--k', '4',
                '--traits', '3', '--ld', '0.88', '--founders', '40', '--missing', '0.019',
                '--related', '0.18', '--seed', '718319', '--out', 'panel', '--force'],
               env=dict(os.environ, OPENBLAS_NUM_THREADS='1'), check=True)
for ext in ('bed', 'bim', 'fam'):
    f = Path('panel.' + ext)
    (root / f).write_bytes(f.read_bytes())
(root/'cut.bed').write_bytes(Path('panel.bed').read_bytes()[:-11])
for ext in ('bim','fam'):
    (root/('cut.'+ext)).write_bytes(Path('panel.'+ext).read_bytes())

def write(file, rows):
    with (root/file).open('w') as out:
        writer = csv.DictWriter(out, fieldnames=list(rows[0]), delimiter='\t', lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)

def table(rows, kind, ident):
    out = []
    for d in rows:
        r = dict(SNP=d.get('SNP', d.get('rsid')))
        r['id.'+kind] = ident
        r[kind] = 'trait'+ident
        for k, alt in [('beta','beta'),('se','standard_error'),('eaf','effect_allele_frequency'),
                       ('effect_allele','effect_allele'),('other_allele','other_allele'),
                       ('pval','p_value'),('samplesize','n')]:
            if k in d or alt in d:
                r[k+'.'+kind] = d.get(k, d.get(alt))
        out.append(r)
    return out

def public(name, kind, ident):
    head,*rows = (source/(name+'.txt')).read_text().splitlines()
    return table([dict(zip(head.split(),s.split())) for s in rows if s.strip()],kind,ident)

write('tel',public('telomere_length','exposure','Tel'))
write('bc',public('bladdercancer','outcome','Cancer'))
def trait(i, kind, ident):
    with open(f'panel.trait{i}.sumstats.tsv') as src:
        return table(csv.DictReader(src,delimiter='\t'), kind, ident)

a,b,y = trait(1,'exposure','AX'),trait(2,'exposure','BY'),trait(3,'outcome','Z')
take = rng.sample(range(221),21)
x,z,w = [[t[i] for i in take] for t in (a,b,y)]
for i,r in enumerate(x+z):
    r['pval.exposure'] = '1e-9' if i%4 else '0.07'
write('x',x)
write('xy',z+x)
write('dup',z+x+[x[3]])
write('w',w)
write('y',y)
write('none',[dict(w[0],SNP='absent')])
hard, flipped = [r.copy() for r in x], [r.copy() for r in w]
for i,(ea,oa,eb,ob) in enumerate([('A','T','T','A'),('T','G','A','C'),('A','G','G','A'),
      ('C','G','C','G'),('AC','A','I','D'),('D','I','G','GG'),('C','A','T','NA'),
      ('A','NA','G','T'),('A','NA','A','NA'),('T','C','NA','G'),('A','C','A','G')]):
    hard[i].update({'effect_allele.exposure':ea,'other_allele.exposure':oa})
    flipped[i].update({'effect_allele.outcome':eb,'other_allele.outcome':ob})
hard[3]['eaf.exposure']='0.42'
flipped[3]['eaf.outcome']='0.58'
flipped[13]['se.outcome']='NA'
hard[16]['eaf.exposure']='NA'
write('mix', hard+[hard[1]])
write('flip', flipped[::-1])
write('two',w+[{**r,'id.outcome':'Second','outcome':'other'} for r in w[::-1]])
dat = [{**u,**v,'mr_keep':'TRUE'} for u,v in zip(x,w)]
write('ok',dat)
write('reverse',dat[::-1])
write('pairs',[{**r,'id.exposure':g} for r in dat[:8] for g in ['007','7']])
write('drop',[dict(r,mr_keep='FALSE') for r in dat])
write('odd',[{**r,'mr_keep':'FALSE' if i%3==1 else 'TRUE'} for i,r in enumerate(dat)])
write('spike',[{**r,'beta.outcome': '2.8' if i==2 else r['beta.outcome']} for i,r in enumerate(dat[:9])])
for n in [1,2,3,4,6,11]:
    write('n'+str(n), dat[:n])
for key,col,value in [('nil','beta.exposure','0'),('zero','se.outcome','0'),
                      ('tiny','pval.exposure','1e-409'),('na','beta.outcome','NA'),
                      ('twin','SNP',x[3]['SNP']),('huge','beta.outcome','1e125')]:
    write(key,[{**dat[0],col:value}]+dat[1:9])
cl = [dict(rsid=r['SNP'],pval=r['pval.exposure'],id='AX',**r) for r in a]
write('assoc',cl)
write('rare',[dict(r,pval=f'1e-{450+i}') for i,r in enumerate(cl[:18])] + [dict(cl[0],rsid='absent',id='solo')])
write('tied',cl[:12]+cl[:1])
for n in (1,9,31,83):
    names = rng.sample([r['SNP'] for r in a],n)
    (root/f'v{n}').write_text('\n'.join(names+['absent',names[0]])+'\n')

calls = {}
def add(name,args):
    assert name not in calls
    cmd = ' '.join(args.split())
    if cmd not in calls.values():
        calls[name] = cmd

add('select','clump --bfile in/panel --in in/assoc --clump-r2 0.17 --clump-kb 6')
add('align','harmonise --exposure in/selected --outcome in/y')
add('estimate','mr --dat in/aligned --seed 601 --heterogeneity --pleiotropy --nboot 153')
add('public','harmonise --exposure in/tel --outcome in/bc')
add('telomere','mr --dat in/public --seed 9991')
for i,(e,o,opt) in enumerate([('x','w',''),('x','none',''),('x','two','2,3'),('x','w','1,2')]+
                           [('mix','flip',v) for v in ('1','2','3','2L')]):
    add(f'h{i}',f'harmonise --exposure in/{e} --outcome in/{o} '+('--action '+opt if opt else ''))
methods = ('wald_ratio two_sample_ml egger_regression egger_regression_bootstrap simple_median '
           'weighted_median penalised_weighted_median ivw ivw_mre ivw_fe simple_mode weighted_mode '
           'weighted_mode_nome simple_mode_nome sign uwr grip').split()
for m in methods:
    d = 'n1' if m=='wald_ratio' else rng.choice(['ok','odd','reverse','n11'])
    add(m,f'mr --dat in/{d} --method-list mr_{m} --seed 371 --nboot 65')
analyses = ['--heterogeneity','--pleiotropy','--singlesnp','--leaveoneout','--directionality','--steiger-filtering']
for i,opt in enumerate(analyses+['--singlesnp --all-method mr_ivw_fe --single-method mr_wald_ratio',
              '--leaveoneout --leaveoneout-method mr_egger_regression',
              '--heterogeneity --heterogeneity-method-list mr_ivw_fe,mr_uwr']):
    add('sens'+str(i),'mr --dat in/odd --mr false --seed 241 '+opt)
for d in ['ok','pairs','n1','n2','n3','n4','n6','drop','twin','tiny','na','zero','nil','huge','reverse']:
    add('check_'+d,'mr --dat in/'+d+' --seed 471 --method-list all --nboot 39 '+' '.join(analyses))
add('usual','mr --dat in/ok --seed 1')
for i in range(32):
    subset = ','.join('mr_'+m for m in rng.sample(methods,rng.randint(2,8)))
    opts = rng.sample(['--phi 1.31','--penk 4','--alpha 0.12']+analyses,rng.randint(1,6))
    add(f'random{i}',f'mr --dat in/{rng.choice(["n11","ok","reverse","odd"])} --seed {rng.randrange(30000)} '
        f'--method-list {subset} --nboot {rng.choice([71,305,1000])} '+' '.join(opts))
for i,fun in enumerate(['mv_multiple','mv_residual','mv_ivw','mv_basic','mv_harmonise_data']):
    options = ['','--harmonise --harmonise-strictness 3','--pval-threshold 0.2']
    if i<2:
        options += ['--intercept','--instrument-specific','--intercept --instrument-specific --harmonise']
    if i==4:
        options = ['--harmonise','--harmonise --harmonise-strictness 1']
    for j,opt in enumerate(options):
        src = 'dup' if i==4 and j else 'xy'
        add(f'multi{i}_{j}',f'mv --exposures in/{src} --outcome in/w --function {fun} {opt}')
add('mv_default','mv --exposures in/xy --outcome in/w')
add('mv_missing','mv --exposures in/xy --outcome in/none --harmonise')
for i,opt in enumerate(['','--OUTLIERtest','--DISTORTIONtest','--OUTLIERtest --DISTORTIONtest',
                        '--all-rows --SignifThreshold 0.25','--run-mr-presso','--run-mr-presso',
                        '--OUTLIERtest','--OUTLIERtest --DISTORTIONtest --SignifThreshold 0.2']):
    d = ['n4','spike','n6','spike','odd','n6','n3','n2','spike'][i]
    add('press'+str(i),f'presso --dat in/{d} --seed {815+i} {opt} --NbDistribution {rng.choice([65,120,159])}')
add('press_default','presso --dat in/n6 --seed 42')
for i in range(12):
    add(f'ld{i}',f'ld --variants in/v{rng.choice([1,9,31,83])} --bfile in/panel '+
        ('--plink-files ' if i%2 else '')+('--with-alleles false' if i%3 else ''))
add('truncated','ld --variants in/v31 --bfile in/cut')
for i in range(15):
    opt = rng.sample(['--clump-r2 0.23','--clump-p 0.015','--clump-kb 2'],i%4)
    if i%2:
        opt += ['--function ld_clump_local --plink-files']
    add(f'clump{i}',f'clump --bfile in/panel --in in/{["assoc","rare","tied"][i%3]} '+' '.join(opt))
for i, option in enumerate(['--phi 1.6','--alpha 0.1','--penk 7']):
    add(f'opt{i}',f'mr --dat in/n11 --method-list all --seed 73 {option}')
add('plain_ld','ld --bfile in/panel --variants in/v83 --plain --plink-files')
add('parallel','mr --dat in/pairs --seed 831 --threads 2 --nboot 99')
add('clump_empty','clump --bfile in/panel --in in/assoc --clump-p 1e-60')
add('loose','mv --exposures in/dup --outcome in/w --harmonise --intercept')
# Larger bootstrap and simulation runs. Reuse a seed on opposite orders.
for i in range(12):
    n = rng.choice([500,1000,1500])
    level = rng.choice([0.025,0.05,0.1,0.2])
    for d in ['ok','reverse','spike','odd']:
        add(f'power{i}_{d}',f'presso --dat in/{d} --seed {9021+i} --NbDistribution {n} '
            f'--SignifThreshold {level} --OUTLIERtest --DISTORTIONtest')
Path('calls').write_text(''.join(f'{k}\t{v}\n' for k,v in calls.items()))
