"""Generate an honest environment/test log; safe to run from a clean source export."""
import argparse
import hashlib
import importlib
import os
from pathlib import Path
import platform
import subprocess
import sys
from datetime import datetime,timezone

ROOT=Path(__file__).resolve().parents[1]
def source_digest():
    paths=[]
    for folder in ("src","tests","scripts","paper"):
        paths.extend(p for p in (ROOT/folder).rglob("*")
                     if p.is_file() and p.suffix in (".py",".tex",".bib",".md"))
    paths.extend(ROOT/p for p in ("requirements.txt","requirements-paper.txt") if (ROOT/p).exists())
    h=hashlib.sha256()
    for p in sorted(paths,key=lambda x:x.relative_to(ROOT).as_posix()):
        h.update(p.relative_to(ROOT).as_posix().encode()+b"\0"+p.read_bytes()+b"\0")
    return h.hexdigest(),len(paths)

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("--output",default="audit/test-run.txt")
    parser.add_argument("--source-id",default="working-tree")
    args=parser.parse_args()
    lines=[]
    def record(s):
        lines.append(str(s));print(s,flush=True)
    record("Spin alignment release verification")
    record("UTC: "+datetime.now(timezone.utc).isoformat())
    record("Source identifier: "+args.source_id)
    record("Python: "+sys.version.replace("\n"," "))
    record("Platform: "+platform.platform())
    for package in ("numpy","scipy"):
        record(package+": "+importlib.import_module(package).__version__)
    digest,count=source_digest()
    record("Source SHA256: "+digest)
    record("Source files hashed: "+str(count))
    env=os.environ.copy()
    env.update(OPENBLAS_NUM_THREADS="1",OMP_NUM_THREADS="1",MKL_NUM_THREADS="1",PYTHONUTF8="1")
    code=0
    for script in ("tests/run_core_tests.py","scripts/check_artifacts.py"):
        record("COMMAND: python "+script)
        p=subprocess.run([sys.executable,script],cwd=ROOT,env=env,
                         stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True,encoding="utf-8")
        record(p.stdout.rstrip())
        record("EXIT CODE: "+str(p.returncode))
        if p.returncode:code=p.returncode;break
    record("OVERALL: "+("PASS" if code==0 else "FAIL"))
    out=Path(args.output)
    if not out.is_absolute():out=ROOT/out
    out.parent.mkdir(parents=True,exist_ok=True)
    out.write_text("\n".join(lines)+"\n",encoding="utf-8",newline="\n")
    return code
if __name__=="__main__":
    raise SystemExit(main())
