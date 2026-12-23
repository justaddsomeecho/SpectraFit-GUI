from pathlib import Path
import shutil, sys, re
src=Path(sys.base_prefix)
dst=Path('dist/SpectraFit GUI/runtime')
dst.mkdir(parents=True,exist_ok=True)
def copy(p):
    target=dst/p.relative_to(src)
    if p.is_dir():
        shutil.copytree(p,target,dirs_exist_ok=True,ignore=shutil.ignore_patterns('__pycache__','tests','test','idlelib','ensurepip','site-packages','*.pyc'))
    else:
        target.parent.mkdir(parents=True,exist_ok=True)
        shutil.copy2(p,target)
for p in ['pythonw.exe','python.exe','LICENSE.txt','DLLs','tcl','Lib']:
    copy(src/p)
for p in src.glob('*.dll'): copy(p)
packages='mpl_toolkits numpy scipy matplotlib PIL pillow cycler dateutil python_dateutil six kiwisolver packaging pyparsing contourpy fontTools threadpoolctl'.lower().split()
site=src/'Lib/site-packages'
for p in site.iterdir():
    if p.suffix=='.whl': continue
    if re.split(r'[.-]',p.name.lower())[0] in packages or p.name.lower().startswith('spectrafit-'): copy(p)
for f in ['__init__.py','models/__init__.py','models/regular.py']: copy(site/'spectrafit'/f)
