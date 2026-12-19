"""A finite-support example from Section V-A. Pure Python, exact fractions, no simulator."""
from fractions import Fraction as F
from itertools import product

speed=F('1.6')
step=F('0.05')
error=F('0.001')
u=F('0.30')
gap=F('0.4')
prior=F('7.26')
loss=F('0.05')
tol=F('0.020')
times=[2+i*gap for i in range(6)]
arrival=[t+F('.035')+(F('.01') if i==5 else F('.1')) for i,t in enumerate(times)]
box=[(F('9'),F('9.2')),(F('1.53'),F('1.6')),(F('1.08'),F('1.20'))]

def robot_brake(state,target):
    d,v,b=state
    return min(d/v-v/(2*b),max(0,(d-u*target-((v-u)**2+u*u)/(2*b))/(v-u)))

def leader(start,duration,desired):
    pos,v=F(0),speed
    for j in range(132):
        now=j*step
        yield now,(pos,v)
        command=desired if start<=now<start+duration else speed
        after=min(v+F('.8')*step,max(v-step,command))
        pos+=step*(v+after)/2
        v=after

def check():
    slow=dict(leader(F('.825'),F(4),F('.20')))
    assert slow[F('6.55')][0]==F('4.636')<F('7.36')
    assert F('9.20')/F('1.3')-F('1.3')/F('2.4')<F('6.55')
    assert max(times)+F('1.26')<F('6.86')
    # The forecast floor cannot bind during this two-second window with bounded errors.
    assert (F('7.36')-4*speed)/speed>error
    w=(2*gap-gap**2/(2*speed)+2*error-F('.713'))*speed/gap
    assert w==F('.156')
    drop=[2*error-t*(1-w/speed)+F('.8')*(t+t*t/(2*speed)) for t in (gap,2*gap)]
    assert drop==[F('.001'),F('.080')]
    assert u*max(drop)/(F('1.52')-u)==F(6,305)<tol
    # This visible prefix activates the alternative decision in the paper.
    path=dict(leader(F('1.735'),F(3),F('.1505')))
    y=[]
    for t,e in zip(times,map(F,('0','0','-.0009','.0009','0','0')),strict=True):
        position,velocity=path[t]
        y.append(t+(8-position)/speed+speed-velocity+F('1.26')+e)
    assert y[3]-y[2]==F(456827,640000)>F('.713') and y[3]-prior>max(drop)
    assert path[times[3]][1]<=w
    assert max(y[:2])<=prior<min(y[2:])
    assert all(y[3]-y[j]<=drop[j-4] for j in (4,5))
    # In (3) these endpoints minimize the positive numerator and maximize its denominator.
    lower=robot_brake((box[0][0],box[1][1],box[2][0]),y[3])
    assert lower==F(75310213,17280000)>arrival[5]+F('.09')
    x=tuple(map(F,('9.18','1.59','1.18')))
    assert all(robot_brake(x,prior)-max(arrival[i],robot_brake(x,y[i]))>tol for i in (2,3))
    assert loss**2-loss**6<=F('.0025')<(1-loss)*loss
    # The following enumeration corroborates the continuous inequalities at the corners.
    masses=[loss**w.bit_count()*(1-loss)**(6-w.bit_count()) for w in range(64)]
    peak=F(0)
    count=0
    for x in product(*box):
        h0=robot_brake(x,prior)
        onsets=[robot_brake(x,goal) for goal in y]
        for delays in product((F(0),F('.09')),repeat=6):
            z=[max(a+b,c) for a,b,c in zip(arrival,delays,onsets,strict=True)]
            risk=F(0)
            for word,mass in enumerate(masses):
                a=min([h0]+[z[j] for j in (2,3,4,5) if not word>>j&1])
                b=min([h0]+[z[j] for j in (2,4,5) if not word>>j&1])
                if b-a>tol:risk+=mass
                count+=1
            peak=max(peak,risk)
    assert count==32768 and peak==loss**2*(1-loss)==F('0.002375')
    print('PASS bounded support. Y1..Y4',[round(float(v),4) for v in y[:4]],'corner cases',count,'peak',peak)
if __name__=='__main__':
    assert __debug__
    check()
