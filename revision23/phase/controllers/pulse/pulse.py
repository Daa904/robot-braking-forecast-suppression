"""Sampled first-action execution on separate lanes. No communication or online search."""
from controller import Robot,Supervisor
from pathlib import Path
import math,sys,os,struct,json,gzip
root=Path(os.environ['BRAKE_RUN'])
period=int(os.environ['BRAKE_PERIOD'])
phase=int(os.environ['BRAKE_PHASE'])
assert period in (5,10,20) and phase in range(0,period,5)
spec=json.loads((root/'scenes.json').read_bytes())
s=sys.argv[1]=='observer'
robot=Supervisor() if s else Robot()
assert robot.getBasicTimeStep()==1
idx=int(robot.getName()[1:])
assert s==(idx==0)
phase+=idx//3
case=spec[idx//3]
key=['A','H','coast'][idx%3]
v,b,u=case['v'],case['b'],case['u']
on=case[key] if key!='coast' else 99.
release=case['clear'] if key!='coast' else 99.
wheels=[robot.getDevice(n) for n in ['front_left','front_right','rear_left','rear_right']]
for wh in wheels:
    wh.setPosition(float('inf'))
    wh.setVelocity(0.)
if s:
    fleet=[robot.getFromDef('BODY'+str(i)) for i in range(15)]
    for obj in fleet:obj.enableContactPointsTracking(5,True)
    motion=bytearray()
    flags=[]
commands=bytearray()
cmd=0.
for tick in range(1,6501):
    if robot.step(1)==-1:sys.exit(1)
    ms=tick-1000
    t=ms/1000
    assert abs(robot.getTime()-tick*.001)<1e-7
    if s:
        for i,obj in enumerate(fleet):
            vx,vy,vz=obj.getVelocity()[:3]
            x,y,z=obj.getPosition()
            pts=obj.getContactPoints(True)
            if len(pts)!=8 or len({q.getNodeId() for q in pts})!=4 or any(abs(q.getPoint()[2])>.005 for q in pts):
                flags.append([tick,i,len(pts)])
            motion.extend(struct.pack('<6d',vx,vy,vz,x,y,z))
    if ms<0:
        cmd=v*min(1.,max(0.,(t+.85)/.5))
    elif (ms-phase)%period==0:
        cmd=max(u,v-b*max(0.,min(t,release)-on))
        if t>=release:cmd=min(v,cmd+2*b*(t-release))
    for wh in wheels:wh.setVelocity(cmd/.06)
    commands.extend(struct.pack('<d',cmd))
with (root/('command-%02d.gz'%idx)).open('xb') as f:f.write(gzip.compress(commands,mtime=0))
if s:
    with (root/'body.gz').open('xb') as f:f.write(gzip.compress(motion,mtime=0))
    (root/'contacts.json').write_text(json.dumps(flags),encoding='utf8')
    for _ in range(5):
        if robot.step(5)==-1:sys.exit(1)
    robot.simulationQuit(0)
while robot.step(5)!=-1:pass
