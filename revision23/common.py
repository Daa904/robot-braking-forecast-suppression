"""Shared imports for the revision 2.3 checks. Set CORE to use a separate archive."""
from pathlib import Path
from hashlib import sha256
import sys, os, json, csv
import numpy as np
HERE=Path(__file__).resolve().parent
CORE=Path(os.getenv('CORE',HERE.parent/'replication'/'core')).resolve()
assert (CORE/'replicate.py').is_file(), 'Set CORE to the archived replication/core directory'
assert __debug__
assert sha256((HERE/'PROTOCOL.md').read_bytes()).hexdigest()=='4d3c8bdd5eb74eeede5f291b726293216dd71a6c0c2eb7a054b8f8fb3cbe6d50'
sys.path.insert(0,str(CORE))
import replicate as rep
from replicate import old,sim,cert,pick
from revision18 import bounded
N=8192
def seed(i):return 12100000139+200003*i
def save(p,obj):
    p=Path(p)
    p.parent.mkdir(parents=True,exist_ok=True)
    with p.open('x',encoding='utf8',newline='\n') as f:
        json.dump(obj,f,indent=2,sort_keys=True,allow_nan=False)
        f.write('\n')
def putcsv(p,rows):
    p=Path(p)
    p.parent.mkdir(parents=True,exist_ok=True)
    with p.open('x',encoding='utf8',newline='') as f:
        w=csv.DictWriter(f,list(rows[0]),lineterminator='\n')
        w.writeheader()
        w.writerows(rows)
def load(p):return json.loads(Path(p).read_bytes())
def digest(a):return sha256(a.tobytes()).hexdigest()
