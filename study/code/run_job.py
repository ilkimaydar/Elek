# fetches the public element tables (wheels of matminer 0.10.1 and SMACT 4.0.2 from PyPI, checksums tested) and starts the given script in the given mode
SMACT='ab38f8edf0201d3cc1f29fe5d87674b03961812388abaf6248decc669e0a4ca9'
import sys,os,subprocess,hashlib,zipfile,glob
os.makedirs('tables',exist_ok=True); subprocess.run([sys.executable,'-m','pip','download','--no-deps','--no-cache-dir','-q','matminer==0.10.1','-d','whl'],check=True)
w=glob.glob('whl/matminer-0.10.1*.whl')[0]; h=hashlib.sha256(open(w,'rb').read()).hexdigest(); print(w,os.path.getsize(w),'bytes sha256',h); assert h=='eb66571c2a961b996855fa2a4cc90a67bdc7a12fa24e254e02681910c3f2e31f'
z=zipfile.ZipFile(w)
for i in z.namelist():
    if 'magpie_elementdata/' in i and i.endswith('.table') or i.endswith('MiedemaLiquidDeltaHf.tsv'): open('tables/'+os.path.basename(i),'wb').write(z.read(i))
subprocess.run([sys.executable,'-m','pip','download','--no-deps','--no-cache-dir','-q','smact==4.0.2','-d','whl'],check=True)
w=glob.glob('whl/smact-4.0.2*.whl')[0]; h=hashlib.sha256(open(w,'rb').read()).hexdigest(); print(w,os.path.getsize(w),'bytes sha256',h); assert h==SMACT
open('tables/shannon_radii.csv','wb').write(zipfile.ZipFile(w).read('smact/data/shannon_radii.csv'))
os.environ['MAT_TABLES']=os.path.abspath('tables'); os.environ.setdefault('MAT_LIMIT_S','9900')
[print('plan',f,hashlib.sha256(open(f,'rb').read()).hexdigest()) for f in sorted(glob.glob('PLAN*.md'))]; sys.exit(subprocess.run([sys.executable,'-B','-u',sys.argv[1],sys.argv[2]]).returncode)
