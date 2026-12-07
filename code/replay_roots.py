"""Replay original registered root certificates in isolation; match fixed outputs."""
import argparse, hashlib, json, shutil, subprocess, sys, tempfile
from pathlib import Path
root=Path(__file__).resolve().parents[1]
if not __debug__: raise RuntimeError("Run without -O")
parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument('--output',type=Path,required=True);out=parser.parse_args().output
out.mkdir(parents=True,exist_ok=False)
expected=json.loads((root/'records/provenance.json').read_text())['replayed_byte_identical']
with tempfile.TemporaryDirectory() as name:
    tmp=Path(name); shutil.copytree(root/'code/legacy',tmp/'src')
    shutil.copy(root/'code/registration.json',tmp);(tmp/'results').mkdir()
    for fn in ['verify_gap','check_predictions','lehmer_pair','check_lehmer','classical_comparison','turing_comparison']:
        subprocess.run([sys.executable,str(tmp/'src'/f'{fn}.py')],check=True)
    for fn,h in expected.items():
        raw=(tmp/'results'/fn).read_bytes()
        if hashlib.sha256(raw).hexdigest()!=h:raise ValueError(f'Fixed result differs: {fn}')
    for p in (tmp/'results').glob('*.json'):shutil.copy(p,out/p.name)
print('Five byte-identical records; timings recorded separately.')
