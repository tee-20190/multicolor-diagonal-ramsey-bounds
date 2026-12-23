"""Recheck invalid data in memory, bypassing the file-integrity gate."""
from copy import deepcopy
from importlib import import_module
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parent
KINDS = ("schur_low", "schur5", "stack", "schur4", "triple", "pair", "boot", "barrier",
         "construction", "general", "retained", "schur2", "schur3", "surface", "diagonal")

def refuse(value):
    raise ValueError("only integer JSON numbers permitted")

def distinct(pairs):
    obj = dict(pairs)
    if len(obj) != len(pairs):
        raise ValueError("duplicate key")
    return obj

def source(name):
    if name == "construction":
        return [36,14,26]
    if name == "barrier":
        return [36,14]
    if name == "general":
        return [10000000, 600, 40000000]
    return json.loads((ROOT/(name+".json")).read_text(encoding="utf-8"),
                      object_pairs_hook=distinct, parse_float=refuse, parse_constant=refuse)

def run(name, data, suffix):
    args = [data]
    if name == "diagonal":
        args.append(source("surface"))
    if name == "stack":
        args.extend([source("retained"),source("boot")])
    return import_module(name+suffix).check(*args)

def negative():
    tests = [
        ("construction", (0,), 35),
        ("construction", (1,), 13),
        ("construction", (2,), 25),
        ("barrier", (0,), 35),
        ("barrier", (1,), 13),
        ("boot", (0,), 1),
        ("boot", (2,0,3), 1),
        ("boot", (2,0,4), 1),
        ("boot", (2,0,5), 9500000000),
        ("pair", (0,3), 96000000),
        ("pair", (1,3), 96000000),
        ("triple", (0,4,"100"), 10**16),
        ("triple", (1,4,"100"), 10**16),
        ("schur4", ("1000",), -1),
        ("schur4", ("1000",), 15*10**18),
        ("schur5", ("10000",), -1),
        ("schur5", ("10000",), 15*10**18),
        ("schur_low", (0,"1000"), -1),
        ("schur_low", (1,"10000"), -1),
        ("schur_low", (0,"1000"), 15*10**25),
        ("schur_low", (1,"10000"), 15*10**25),
        ("stack", (0,3), 10**8),
        ("stack", (0,4,2), 0),
        ("stack", (0,4,3,3,0,4), 0),
        ("stack", (0,4,3,3,0,3), 1),
        ("stack", (0,4,3,1), 99999999),
        ("stack", (1,6), 1),
        ("general", (0,), 9999999),
        ("general", (1,), 500),
        ("retained", (0,0,0), 0),
        ("retained", (0,1,4), 1),
        ("retained", (1,7,9), 0),
        ("retained", (2,80,3), 0),
        ("retained", (3,1,0), 0),
        ("retained", (3,), []),
        ("schur2", (0,3), 96000000),
        ("schur2", (1,4), 0),
        ("schur3", ("100",), -1),
        ("schur3", ("100",), 15*10**15),
        ("surface", (0,1), 1),
        ("surface", (0,2,0,1), 1),
        ("surface", (0,2,0,3), 1),
        ("surface", (0,3,6), 1),
        ("diagonal", (1,), 1),
        ("diagonal", (3,1,2), 1),
        ("diagonal", (4,0), 5),
        ("diagonal", (5,), [30,30,30,1,1,1]),
    ]
    for name, path, replacement in tests:
        bad = source(name)
        row = bad
        for key in path[:-1]:
            row = row[key]
        if row[path[-1]] == replacement:
            raise RuntimeError("ineffective negative test")
        row[path[-1]] = replacement
        for suffix in ("", "_recount"):
            try:
                run(name,deepcopy(bad),suffix)
            except ValueError:
                continue
            raise RuntimeError(f"{name}{suffix} failed to reject mutation {path}")
    print("PASS",len(tests),"mutations rejected separately by both implementations")

if __name__ == "__main__":
    negative()
