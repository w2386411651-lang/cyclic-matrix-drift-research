from pathlib import Path
from hashlib import sha256
from zipfile import ZipFile,ZIP_DEFLATED
from posixpath import normpath,dirname,join
import re,json,sys,subprocess
names=['README.md', 'problem.md', 'game.md', 'lower.md', 'transfer.md', 'upper.md', 'compress.md', 'transport.md', 'trim.md', 'path.md', 'strict.md', 'regular.md', 'flat.md', 'tails.md', 'escape.md', 'algorithm.md', 'example.md', 'switch.md', 'jump.md', 'lim.md', 'cross.md', 'finite.md', 'scope.md', 'checks.md', 'plan.md', 'develop.md', 'proofs.html', 'game.pdf', 'game.tex', 'ratio.pdf', 'joint.pdf', 'transition.pdf', 'coefficient.pdf', 'verify.py', 'exact_test.py', 'exact_test-results.json', 'switch_test.py', 'switch_test-results.json', 'compress_test.py', 'compress_test-results.json', 'flat_test.py', 'flat_test-results.json']
for name in names:
 if name.endswith(('.zip','.npz','.pdf')):continue
 s=Path(name).read_text('utf8')
 assert all(t not in s for t in ('D:/','C:/Users','@gmail','sk-proj-','ghp_','github_pat_')),name
 if name.endswith('.md'):
  plain=re.sub(r'\$\$[\s\S]+?\$\$|\$[^$\n]+\$', ' ',s)
  for link in re.findall(r'\]\((.*?)\)',plain):
   if link.startswith('https://'):continue
   if link == 'SHA256.json':continue
   assert normpath(join(dirname(name),link)) in names,(name,link)
hashes={name:sha256(Path(name).read_bytes()).hexdigest() for name in names}
Path('SHA256.json').write_bytes((json.dumps(hashes,indent=2)+'\n').encode())
p=Path('cyclic-game-local.zip')
d=Path('checked-game')
d.mkdir(exist_ok=True)
with ZipFile(p,'w',ZIP_DEFLATED,compresslevel=7) as z:
 for n in names+['SHA256.json']:z.write(n)
with ZipFile(p) as z:
 assert z.testzip()==None
 z.extractall(d)
 assert len(z.namelist())==len(names)+1
 assert all(z.read(n)==(d/n).read_bytes()==Path(n).read_bytes() for n in z.namelist())
print(p.name,p.stat().st_size,len(names)+1,'files copied',flush=True)
r=subprocess.run([sys.executable,'-I','-B','-X','utf8','verify.py',str(Path('../../.research-deps').resolve())],cwd=d,capture_output=True,encoding='utf8')
if r.returncode:
 print(r.stderr[-1600:],r.stdout[-500:]);r.check_returncode()
report=json.loads(r.stdout)
assert report['files']==len(names) and len(report['checks'])==4
record=dict(name=p.name,sha256=sha256(p.read_bytes()).hexdigest(),results=report)
Path('receipt.json').write_bytes(json.dumps(record,ensure_ascii=False,indent=2).encode())
print(record['sha256'],report,flush=True)