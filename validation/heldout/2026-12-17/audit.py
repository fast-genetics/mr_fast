"""Check dispositions, diagnostics, correction notices and cross-build equality."""
import hashlib
import json
import subprocess
import sys
from pathlib import Path
from compare import read, same, byte_difference, differences
from seed import pair_seed

binary=Path(sys.argv[1]).resolve()
out=Path(sys.argv[2])
plan=json.loads(Path('manifest.json').read_text())
base=out/'controls'
base.mkdir(exist_ok=True)
assert (out/'binary.sha256').read_text().strip()==hashlib.sha256(binary.read_bytes()).hexdigest()
fingerprints={}
controls=[]
for name, line in plan['calls'].items():
    cmd=line.split()
    for mode in ['exact','default']:
        folder=out/mode
        def file(suffix):
            return folder/(name+'.'+suffix)
        err=file('stderr').read_text()
        log=file('log').read_text()
        assert 'exit status: '+file('status').read_text() in log,name
        if '--plink-files' in cmd:
            assert 'PLINK exit status: 0' in log
        sha=hashlib.sha256()
        for p in sorted(folder.glob(name+'.*')):
            data=p.read_bytes()
            if p==file('stderr') or p==file('log'):
                data=data.replace(str(folder).encode()+b'/',b'OUT/')
            if p==file('log'):
                data=data.split(b'\n',1)[1] # version
            sha.update(p.name.encode()+b'\0'+hashlib.sha256(data).digest())
        fingerprints[mode+'/'+name]=sha.hexdigest()
        pair=name in ('check_pairs','parallel')
        if mode=='exact':
            ref=json.loads(((Path('inferred') if pair else Path('expected'))/(name+'.json')).read_text())
            assert [s[9:] for s in err.splitlines() if s.startswith('Warning: ')]==ref['warnings'],name
            errors=[s.split(': ',1)[1] if s.startswith('Error: ') else s[18:] for s in err.splitlines()
                    if s.startswith(('Error: ','mr_fast: stopped: '))]
            assert errors==ref['errors'],(name,errors,ref['errors'])
            if pair:
                for k,t in ref['tables'].items():
                    h,rows=read(file(k+'.tsv'))
                    assert h==t['names'] and len(rows)==len(t['values'][0])
                    for j,(typ,vals) in enumerate(zip(t['types'],t['values'])):
                        assert all(same(x,r[j],typ) for x,r in zip(vals,rows)),(name,k,h[j])
            continue
        messages=read(file('messages.tsv'))[1] if file('messages.tsv').exists() else []
        for row in messages:
            assert row[-1] in err and row[-1] in log,(name,row[-1])
        if pair:
            s=cmd[cmd.index('--seed')+1]
            ref=json.loads(Path('expected/'+name+'.pair.json').read_text())
            for k,t in ref['tables'].items():
                h,rows=read(file(k+'.tsv'))
                assert len(rows)==len(t['values'][0])
                for i,r in enumerate(rows):
                    x=t['values'][t['names'].index('id.exposure')][i]
                    assert r[h.index('seed')]==str(pair_seed(s,x,'Z')) and r[h.index('id.exposure')]=='7'
        if name=='h2':
            h,rows=read(file('harmonised.tsv'))
            eh,orig=read((out/'exact'/'h2.harmonised.tsv'))
            assert h==eh and rows==sorted(orig,key=lambda r:r[h.index('id.outcome')]!='Z')
        notices={r[-1].split(':')[0] for r in messages if r[-2]=='changed'}
        if 'mr_fast: clump-tiny-p:' in err:
            notices.add('clump-tiny-p')
        if notices:
            assert all(n+':' in err and n+':' in log for n in notices)
            opts=sorted(notices)
            if any(n.startswith('steiger-') for n in notices):
                opts=sorted(set(opts+['steiger-r-from-beta','steiger-kept-variants','steiger-alignment','steiger-outcome-r','steiger-p-zero']))
            proc=subprocess.run([binary,*cmd,'--out',base/name,'--without',','.join(opts)],capture_output=True)
            for ext,data in [('stdout',proc.stdout),('stderr',proc.stderr),('status',str(proc.returncode).encode())]:
                (base/(name+'.'+ext)).write_bytes(data)
            remaining=list(differences(name,cmd,'default',base))
            for diff in remaining:
                assert diff=='PLINK log missing Note: No phenotypes present.' or (
                    pair and ('.id.exposure: 007 != 7' in diff or ': seed ' in diff)),(name,diff)
            controls.append([name,','.join(sorted(notices))])
assert byte_difference(b'0'+Path('expected/ld1.ld').read_bytes()[1:],
                       (out/'exact/ld1.ld').read_bytes())==0
(out/'controls.tsv').write_text(''.join('\t'.join(r)+'\n' for r in controls))
(out/'hashes.json').write_text(json.dumps(fingerprints,indent=2)+'\n')
if len(sys.argv)>3:
    for name in ('hashes.json','controls.tsv','exact.json','default.json'):
        a,b=out/name,Path(sys.argv[3])/name
        assert a.read_bytes()==b.read_bytes(),name
print(len(fingerprints),'runs checked,',len(controls),'correction controls')
