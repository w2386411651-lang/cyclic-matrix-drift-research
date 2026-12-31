from pathlib import Path
from hashlib import sha256
from zipfile import ZipFile,ZIP_DEFLATED
from posixpath import normpath,dirname,join
import re,json,sys,subprocess
names=["README.md", "model.md", "small.md", "scalar.md", "numeric.md", "path.md", "pad.md", "pool.md", "locate.md", "separate.md", "extract.md", "asym1.md", "asym2.md", "asym3.md", "asym4.md", "asym5.md", "strong.md", "discussion.md", "checks.md", "proofs.html", "frontier.pdf", "frontier.tex", "previous.pdf", "calculator.html", "verify.py", "finite_test.py", "finite_test-results.json", "intertwine_test.py", "intertwine_test-results.json", "selection_test.py", "selection_test-results.json", "pooling_test.py", "pooling_test-results.json"]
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
p=Path('cyclic-frontier-local.zip')
d=Path('checked-frontier')
d.mkdir(exist_ok=True)
with ZipFile(p,'w',ZIP_DEFLATED,compresslevel=7) as z:
 for n in names+['SHA256.json']:z.write(n)
with ZipFile(p) as z:
 assert z.testzip()==None
 z.extractall(d)
 assert len(z.namelist())==len(names)+1
 assert all(z.read(n)==(d/n).read_bytes()==Path(n).read_bytes() for n in z.namelist())
print(p.name,p.stat().st_size,len(names)+1,'files copied',flush=True)
r=subprocess.run([sys.executable,'-I','-B','-X','utf8','verify.py'],cwd=d,capture_output=True,encoding='utf8')
if r.returncode:
 print(r.stderr[-1600:],r.stdout[-500:]);r.check_returncode()
report=json.loads(r.stdout)
assert report['files']==len(names) and len(report['checks'])==4
record=dict(name=p.name,sha256=sha256(p.read_bytes()).hexdigest(),results=report)
Path('receipt.json').write_bytes(json.dumps(record,ensure_ascii=False,indent=2).encode())
print(record['sha256'],report,flush=True)