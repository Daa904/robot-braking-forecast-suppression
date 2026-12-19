"""Check raw traces and recover command / body thresholds from physics ticks."""
from run import HERE,CASES,sha
from pathlib import Path
import sys,json,csv,gzip
import numpy as np

def first(test,ms):
    return int(ms[test][0]) if test.any() else None
def diff(a,b):
    return None if a is None or b is None else b-a

def extract(source,target,periods):
    specs=json.loads((HERE/'scenes.json').read_bytes())
    events=[]
    pairs=[]
    ctrl=HERE/'controllers'/'pulse'/'pulse.py'
    for period,block in periods:
        phase=block
        sub=source/f'p{period:02}-{phase:02}'
        meta=json.loads((sub/'meta.json').read_bytes())
        assert (meta['period'],meta['phase'],meta['status'])==(period,phase,0)
        assert meta['inputs']==list(map(sha,[HERE/'worlds'/'replay.wbt',ctrl,HERE/'PLAN.md',HERE/'scenes.json']))
        for name,code in meta['traces'].items():assert sha(sub/name)==code
        flags=json.loads((sub/'contacts.json').read_bytes())
        assert all(tick<1000 for tick,_,_ in flags)
        raw=np.frombuffer(gzip.decompress((sub/'body.gz').read_bytes()),'<d').reshape(6500,15,6)
        assert np.isfinite(raw).all()
        assert abs(raw[999:,:,4]-(np.arange(15)-7)*.6).max()<.002
        assert np.max(abs(raw[999:,:,5]-.06))<.001
        ms=np.arange(1,6501)-1000
        for i,scene in enumerate(specs):
            phase=block+i
            origin=scene['A']*1000
            prior=(ms>=origin-600)&(ms<origin-100)
            assert prior.sum()==500
            for j,rule in enumerate(['A','H','coast']):
                k=i*3+j
                v=raw[:,k,0]
                cmd=np.frombuffer(gzip.decompress((sub/f'command-{k:02}.gz').read_bytes()),'<d')
                cruise=v[prior].mean()
                ref=scene['v']
                assert abs(cruise-ref)<1e-4 and abs(v[prior]-cruise).max()<1e-4
                start=scene.get(rule,99.)
                release=scene['clear'] if rule!='coast' else 99.
                # Closed form of the zero-order hold, evaluated independently of the controller loop.
                t=((ms-phase)//period*period+phase)*.001
                desired=np.minimum(ref,np.maximum(scene['u'],ref-scene['b']*np.maximum(0,np.minimum(t,release)-start))+2*scene['b']*np.maximum(0,t-release))
                assert np.max(abs(cmd[ms>=0]-desired[ms>=0]))<1e-12
                command=first((ms>=0)&(cmd<ref-1e-10),ms)
                assert command==(((int(start*1000)-phase)//period+1)*period+phase if start<release else None)
                drops=[first((ms>=0)&(v<=(1-pct/100)*cruise),ms) for pct in (.5,1,2)]
                if command is None:assert drops==[None]*3
                else:assert all(x is not None and x>command for x in drops)
                events.append(dict(period=period,phase=phase,case=scene['case'],rule=rule,first_event_ms=start*1000 if j<2 else None,
                    command_ms=command,body05_ms=drops[0],body1_ms=drops[1],body2_ms=drops[2],
                    cruise_mps=float(cruise),pre_range=float(np.ptp(v[prior])),start_contacts=len(flags)))
            a,h=events[-3:-1]
            pairs.append(dict(period=period,phase=phase,case=scene['case'],**{k:diff(a[k],h[k]) for k in ('first_event_ms','command_ms','body05_ms','body1_ms','body2_ms')}))
    target.mkdir(parents=True,exist_ok=True)
    for key,data in [('events',events),('delays',pairs)]:
        with (target/(key+'.csv')).open('x',encoding='utf8',newline='') as f:
            w=csv.DictWriter(f,list(data[0]),lineterminator='\n')
            w.writeheader()
            w.writerows(data)
    print('PASS',len(periods),'worlds',len(events),'traces',len(pairs),'pairs',sum(x['command_ms'] is None for x in pairs),'unpaired drops')
    for case in specs[:1]:print(case['case'],[(p['period'],p['phase'],p['command_ms'],p['body1_ms']) for p in pairs if p['case']==case['case']])
if __name__=='__main__':extract(Path(sys.argv[1]),Path(sys.argv[2]),[(20,0)] if '--pilot' in sys.argv else CASES)
