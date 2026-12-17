"""Compare upstream columns and diagnostics to captured CLI outputs."""
import csv
import json
import struct
import sys
from pathlib import Path
from seed import pair_seed

def same(expected, actual, typ):
    if expected in ('NA',None) or actual in ('NA',''):
        return expected in ('NA',None,'') and actual in ('NA','')
    if typ in ('double','integer'):
        try:
            return struct.pack('>d',float(expected)) == struct.pack('>d',float(actual))
        except ValueError:
            return False
    return expected == actual

def read(p):
    with p.open(newline='') as src:
        t = list(csv.reader(src,delimiter='\t',quoting=csv.QUOTE_NONE))
    return (t[0],t[1:]) if t else ([],[])

def byte_difference(a,b):
    if a==b:
        return None
    return next((i for i,(x,y) in enumerate(zip(a,b)) if x!=y),min(len(a),len(b)))

def compact(text):
    return ' '.join(text.split())

def differences(name,cmd,mode,base):
    paired = mode=='default' and cmd[0] in ('mr','presso')
    expected = Path('expected')
    def output(suffix):
        return base/(name+'.'+suffix)
    ref = json.loads((expected/(name+('.pair' if paired else '')+'.json')).read_text())
    want = ref['status'][0]
    status = int(output('status').read_text())
    if want!=status:
        yield f'exit {want} != {status}'
    if output('stdout').read_bytes():
        yield 'unexpected stdout'
    stderr = compact(output('stderr').read_text())
    diagnostics = output('messages.tsv')
    if diagnostics.exists():
        header,messages = read(diagnostics)
    else:
        messages = []
    for kind in ['errors','warnings']:
        for text in dict.fromkeys(ref[kind]):
            if compact(text) not in stderr:
                yield f'missing {kind[:-1]} on stderr: {text}'
            if mode=='default' and cmd[0] in ('mr','presso','harmonise','clump') and want!=3:
                if not any(m[-2:]==[kind[:-1],text] for m in messages):
                    yield f'missing {kind[:-1]} in messages: {text}'
    for msg in messages:
        if msg[-2] in ('warning','error') and msg[-1] not in ref[msg[-2]+'s']:
            yield f'unexpected {msg[-2]} {msg[-1]}'
    for ext in ('ld','clumped'):
        src = expected/(name+'.'+ext)
        dst = output(ext)
        if src.exists()!=dst.exists():
            yield f'{ext}: file presence'
        elif src.exists():
            i = byte_difference(src.read_bytes(),dst.read_bytes())
            if i is not None:
                yield f'{ext}: byte {i}'
    if '--plink-files' in cmd:
        log = output('plink.log')
        if not log.exists():
            yield 'missing PLINK log'
        else:
            lines = log.read_text().splitlines()
            for line in (expected/(name+'.log')).read_text().splitlines():
                if line not in lines:
                    yield 'PLINK log missing '+line
    tables = ref['tables'] or {}
    for k,tab in tables.items():
        path = output(k+'.tsv')
        if not path.exists():
            yield k+': missing file'
            continue
        h,rows = read(path)
        cols = tab['names']
        n = len(tab['values'][0]) if cols else 0
        if n!=len(rows):
            yield f'{k}: {n} rows != {len(rows)}'
        if any(len(r)!=len(h) for r in rows):
            yield f'{k}: ragged input'
            continue
        if k=='ld' and h:
            h[0]='variant'
        if k=='presso_global':
            h = h[:4]+['RSSobs','Pvalue','indices','coef','p']+h[9:] if h[4:9]==[
                'Global Test RSSobs','Global Test Pvalue','Distortion Test Outliers Indices',
                'Distortion Test Distortion Coefficient','Distortion Test Pvalue'] else h
        if k=='mv_marginal_outcome':
            ids = ['AX','BY'] if '--harmonise' in cmd else ['BY','AX']
            if h[1:]!=ids:
                yield f'{k}: {h}'
            if [r[0] for r in rows]!=[r[0] for r in read(Path('in/w'))[1]]:
                yield k+': SNP order'
            h = ['SNP','V1','V2']
        if k=='mv_plots':
            ids = ['AX','BY'] if '--harmonise' in cmd else ['BY','AX']
            for r in rows:
                r[0] = ids[int(r[0])-1]
            if h[:3]==['plot','x','y']:
                h[:3] = ['id.exposure','xlab','ylab']
        for field,typ,values in zip(cols,tab['types'],tab['values']):
            if field not in h:
                yield f'{k}: missing {field}'
                continue
            j = h.index(field)
            for i,(exp,row) in enumerate(zip(values,rows),start=1):
                if not same(exp,row[j],typ):
                    yield f'{k}[{i}].{field}: {exp} != {row[j]}'
                    break
        if paired and rows:
            if 'seed' not in h:
                yield k+': missing seed'
            else:
                s = cmd[cmd.index('--seed')+1] if '--seed' in cmd else 1
                for i,r in enumerate(rows,1):
                    val = pair_seed(s,r[h.index('id.exposure')],r[h.index('id.outcome')])
                    if str(val)!=r[h.index('seed')]:
                        yield f'{k}[{i}]: seed {val} != {r[h.index("seed")]}'
                        break
    for p in base.glob(name+'.*.tsv'):
        section = p.name[len(name)+1:-4]
        if section in tables or section=='messages':
            continue
        header,rows = read(p)
        if section=='presso_global' and mode=='exact' and want==1:
            if [r[header.index('message')] for r in rows]!=ref['errors']:
                yield 'wrong global error text'
            continue
        if rows or (mode=='exact' and cmd[0]!='presso'):
            yield f'unexpected {section} ({len(rows)} rows)'

if __name__=='__main__':
    out = Path(sys.argv[1])
    calls = json.loads(Path('manifest.json').read_text())['calls']
    for mode in ('exact','default'):
        answers = {k:list(differences(k,c.split(),mode,out/mode)) for k,c in calls.items()}
        (out/(mode+'.json')).write_text(json.dumps(answers,indent=2)+'\n')
        print(mode,sum(not v for v in answers.values()),'of',len(answers))
