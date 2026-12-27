"""Compile the current mathematical paper with XeLaTeX, from any directory."""
from pathlib import Path
import argparse
import shutil
import subprocess

ROOT = Path(__file__).resolve().parents[1]

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--xelatex', default='xelatex')
    args = parser.parse_args()
    engine = shutil.which(args.xelatex)
    if engine is None:
        candidate = Path(args.xelatex)
        if candidate.is_file():
            engine = str(candidate.resolve())
        else:
            raise SystemExit('XeLaTeX not found; supply --xelatex with its full path.')
    out = ROOT / '.qa' / 'teaching'
    out.mkdir(parents=True, exist_ok=True)
    for _ in range(2):
        proc = subprocess.run([engine, '-interaction=nonstopmode', '-halt-on-error',
                               '-output-directory=.qa/teaching',
                               'delivery/latex/heart_poisson_report.tex'],
                              cwd=ROOT, capture_output=True)
        (out / 'heart_poisson_report-build.txt').write_bytes(proc.stdout + proc.stderr)
        if proc.returncode:
            raise SystemExit('XeLaTeX failed; inspect .qa/teaching/heart_poisson_report.log')
    dest = ROOT / 'delivery' / 'heart_poisson_report.pdf'
    shutil.copy2(out / dest.name, dest)
    print(dest)

if __name__ == '__main__':
    main()
