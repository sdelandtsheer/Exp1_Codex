"""Run through E6 in protocol order."""
from pathlib import Path
import subprocess
import sys
if __name__ == '__main__':
    root = Path(__file__).resolve().parents[2]
    subprocess.run([sys.executable,str(root/'run.py'),'--until','E6'],cwd=root,check=True)
