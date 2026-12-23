"""Copy only startup inputs to a diagnostic directory, leaving real cases untouched."""
import json
import os
from pathlib import Path
import shutil
import tempfile

root = Path(os.environ.get('SHC_CASE_ROOT', Path(__file__).resolve().parent)).resolve()
manifest = json.loads((root/'manifest.json').read_text())
name = manifest[0]['name']
if Path(name).name != name:
    raise ValueError('Invalid case name')
source = root/'cases'/name
diagnostics = root/'diagnostics'
diagnostics.mkdir(exist_ok=True)
target = Path(tempfile.mkdtemp(prefix='startup-'+os.environ.get('SLURM_JOB_ID','local')+'-', dir=diagnostics))
for filename in ['case.json','20nm.morse.data','potential_cross.inc']:
    shutil.copy2(source/filename, target/filename)
shutil.copytree(source/'potentials', target/'potentials')
print(target)
