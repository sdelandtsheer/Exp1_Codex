"""Replay in a local disposable clone outside the two frozen project trees."""
from pathlib import Path
import subprocess
import sys
import hashlib
import shutil
import json
import time

I = Path(__file__).resolve().parent
ROOT = I.parent
S = "spaceclones/data/"
NEW = I / "local/replay"


def git(*args,cwd=ROOT):
    return subprocess.check_output(["git",*args],cwd=cwd,text=True).strip()


def stage():
    """Copy cached public inputs only, never tables from the joint output."""
    if not NEW.exists():
        git("clone","--quiet","--no-hardlinks",str(ROOT),str(NEW))
    assert NEW.resolve().parent==(I/"local").resolve()
    assert git("rev-parse","--show-toplevel",cwd=NEW).lower()==NEW.as_posix().lower()
    files=list((I/"local/geo").glob("GSM*"))
    files+=list((ROOT/S/"processed/D2").glob("*.h5ad"))
    files+=list((ROOT/S/"revision/control").glob("??*.tsv*"))
    files+=list((ROOT/S/"raw/D6").glob("GSM*"))
    cfg=json.loads((NEW/"integration/design/lock.json").read_text())
    for key,_,_,split in cfg["sections"]:
        if split=="context":
            files.append(ROOT/S/"processed"/(key+".h5ad"))
    for source in set(files):
        target=NEW/source.relative_to(ROOT)
        target.parent.mkdir(exist_ok=True,parents=True)
        if not target.exists():
            shutil.copyfile(source,target)
    return git("rev-parse","HEAD",cwd=NEW)


def run():
    version=stage()
    log=I/"local/replay.json"
    d={"source":version,"stages":{}}
    for st in ["benchmark","regions"]:
        start=time.monotonic()
        subprocess.run([sys.executable,"integration/run.py",st],cwd=NEW,check=True)
        d["stages"][st]=round(time.monotonic()-start,2)
        log.write_text(json.dumps(d,indent=2))


if __name__=="__main__":
    run()
