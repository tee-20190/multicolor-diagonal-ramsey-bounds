"""Self-contained entry point for the numerical proof obligations."""
import ast
import hashlib
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parent

def need(condition, message):
    if not condition:
        raise ValueError(message)

def integrity():
    index = ROOT/"SHA256SUMS.txt"
    files = {x.name:x for x in ROOT.iterdir() if x.is_file() and x!=index}
    need(all(not p.is_symlink() and (p.is_file() or p.name=="__pycache__")
             for p in ROOT.iterdir()),"invalid archive structure")
    expected = "".join(hashlib.sha256(p.read_bytes()).hexdigest()+"  "+name+"\n"
                       for name,p in sorted(files.items()))
    need(index.read_bytes()==expected.encode("ascii"),"SHA-256 or inventory mismatch")
    print("PASS",len(files),"manifest entries")

def syntax():
    modules = list(ROOT.glob("*.py"))
    longest = 0
    for p in modules:
        data = p.read_text(encoding="utf-8")
        longest = max(longest,len(data.splitlines()))
        for n in ast.walk(ast.parse(data)):
            if isinstance(n,ast.Constant):
                need(type(n.value) not in (float,complex),p.name+" inexact literal")
            if isinstance(n,ast.Call) and isinstance(n.func,ast.Name):
                need(n.func.id not in ("float","complex","eval","exec"),"unexpected call")
            if isinstance(n,ast.Assert):
                raise ValueError("optimization-dependent test")
    need(longest<=120,"module too long")
    print("PASS",len(modules),"modules, maximum",longest,"lines, no inexact literals")

def verify_kind(task):
    from negative_controls import run,source
    tag,suffix = task
    need(run(tag,source(tag),suffix) is True, tag+suffix)
    return tag

def main():
    sys.dont_write_bytecode = True
    integrity()
    syntax()
    from negative_controls import KINDS,negative
    from concurrent.futures import ProcessPoolExecutor
    jobs = [(kind,suffix) for kind in KINDS for suffix in ("","_recount")]
    with ProcessPoolExecutor(max_workers=4) as workers:
        reports = list(workers.map(verify_kind,jobs))
    for kind in KINDS:
        need(reports.count(kind)==2,kind)
        print("PASS",kind,"primary + independent recount",flush=True)
    negative()
    print("Finite certificates passed. Review the analytic proofs separately.")

if __name__=="__main__":
    main()
