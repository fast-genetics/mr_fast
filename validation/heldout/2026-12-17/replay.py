"""Freeze upstream results, or verify and run a binary once per case and mode."""
from pathlib import Path
import hashlib
import json
import os
import subprocess
import sys

def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def manifest():
    files = [Path(p) for p in ('protocol.md','generate.py','original.R','plink-record','seed.py','seeds','calls','replay.py')]
    files += sorted(Path('in').iterdir()) + sorted(Path('expected').iterdir())
    runs = dict(row.split('\t') for row in Path('calls').read_text().splitlines())
    for name,cmd in runs.items():
        assert Path(f'expected/{name}.json').is_file()
        if cmd.split()[0] in ('mr','presso'):
            assert Path(f'expected/{name}.pair.json').is_file()
    return {'calls':runs,'sha256':{str(p):digest(p) for p in files}}

if __name__ == '__main__':
    plan = manifest()
    target = Path('manifest.json')
    if sys.argv[1]=='freeze':
        with target.open('x') as file:
            json.dump(plan,file,indent=2)
            file.write('\n')
        print(digest(target))
    else:
        if digest(target)!=sys.argv[3] or plan!=json.loads(target.read_text()):
            sys.exit('Changed manifest, harness, inputs or upstream results')
        binary, out = Path(sys.argv[1]).resolve(),Path(sys.argv[2])
        out.mkdir()
        sha = digest(binary)
        (out/'binary.sha256').write_text(sha+'\n')
        env = dict(os.environ, LC_ALL='C', TZ='UTC', OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1')
        for mode in ['exact','default']:
            base = out/mode
            base.mkdir()
            for name,cmd in plan['calls'].items():
                argv = [binary,*cmd.split(),'--out',base/name]
                if mode=='exact':
                    argv.append('--exact')
                r = subprocess.run(argv,env=env,capture_output=True)
                for ext,data in [('status',str(r.returncode).encode()),('stdout',r.stdout),('stderr',r.stderr)]:
                    (base/(name+'.'+ext)).write_bytes(data)
        if digest(binary)!=sha or manifest()!=plan:
            sys.exit('Changed during execution')
        print(sha)
