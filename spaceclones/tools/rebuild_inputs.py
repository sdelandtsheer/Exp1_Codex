"""Copy and verify pinned raw inputs for a separate, local clean checkout."""
import csv
import hashlib
from pathlib import Path
import shutil
import sys


def stage(src, dest):
    if not src.is_dir() or dest.exists() or src.resolve()==dest.resolve():
        raise ValueError("Supply the raw directory and a new destination")
    n = size = 0
    for manifest in sorted(src.glob("*/MANIFEST.tsv")):
        target = dest/manifest.parent.name
        target.mkdir(parents=True)
        with manifest.open(encoding="utf-8-sig",newline="") as stream:
            for rec in csv.DictReader(stream,delimiter="\t"):
                name = rec["name"]
                if Path(name).name!=name or name in (".","..") or ":" in name:
                    raise ValueError("Invalid manifest filename")
                source = manifest.parent/name
                path = target/name
                if source.is_symlink() or path.exists():
                    raise ValueError(name)
                shutil.copyfile(source,path)
                with path.open("rb") as f:
                    sha = hashlib.file_digest(f,"sha256").hexdigest()
                if path.stat().st_size != int(rec['size']) or sha != rec['sha256']:
                    raise ValueError(f"Source mismatch {name}")
                n += 1
                size += path.stat().st_size
        shutil.copyfile(manifest,target/manifest.name)
        print(manifest.parent.name,n,size,flush=True)
    if n==0:
        raise ValueError("No inputs found")


if __name__ == "__main__":
    stage(Path(sys.argv[1]),Path(sys.argv[2]))
