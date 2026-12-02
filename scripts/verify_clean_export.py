"""Verify the staged Git tree in a fresh export, then retain its actual audit log.

Stage the intended release files first. This script does not stage or commit.
The exported tree precedes the generated audit-log updates; source hashes are
recorded separately so the mathematical/code source is unambiguous.
"""
import argparse
from datetime import datetime,timezone
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import zipfile

ROOT=Path(__file__).resolve().parents[1]
def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("--git",default="git")
    args=parser.parse_args()
    tree=subprocess.check_output([args.git,"write-tree"],cwd=ROOT,text=True).strip()
    out=ROOT/"tmp";out.mkdir(exist_ok=True)
    archive=out/("staged-"+tree+".zip")
    subprocess.run([args.git,"archive","--format=zip","--output="+str(archive),tree],
                   cwd=ROOT,check=True)
    exported=Path(tempfile.mkdtemp(prefix="clean-source-",dir=out))
    with zipfile.ZipFile(archive) as z:
        names=z.namelist()
        if any(Path(p).is_absolute() or ".." in Path(p).parts for p in names):
            raise RuntimeError("Unexpected archive path")
        z.extractall(exported)
    env=os.environ.copy();env["PYTHONUTF8"]="1"
    subprocess.run([sys.executable,"scripts/run_audit.py","--output","audit/test-run.txt",
                    "--source-id","staged Git tree "+tree],
                   cwd=exported,env=env,check=True)
    shutil.copyfile(exported/"audit/test-run.txt",ROOT/"audit/test-run.txt")
    record={"status":"PASS","utc":datetime.now(timezone.utc).isoformat(),
            "source_tree":tree,"exported_files":sum(not n.endswith("/") for n in names),
            "archive_sha256":hashlib.sha256(archive.read_bytes()).hexdigest(),
            "method":"git archive of staged tree; fresh directory; actual interpreter",
            "scope":"Core tests and JSON validation; no ignored local files or downloaded papers",
            "note":"The tree precedes generated audit-log updates; source-content SHA256 is in test-run.txt"}
    (ROOT/"audit/clean-export.json").write_text(json.dumps(record,indent=2)+"\n",
                                             encoding="utf-8",newline="\n")
    print("CLEAN SOURCE EXPORT VERIFIED",tree)
if __name__=="__main__":
    main()
