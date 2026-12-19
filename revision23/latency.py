"""Time single causal paths. No retrospective search or validation inside a decision."""
from common import *
from time import perf_counter_ns as clock
import platform,tracemalloc
from array import array
g=old.geometry
def dy(x):
    n=int(x*(1<<53))
    assert n/(1<<53)==x
    return 100*n

class Sender:
    def __init__(self,box,p,calendar,rule,label):
        self.box,self.p,self.cal=box,p,calendar
        self.b=tuple(map(dy,box))
        self.pr=dy(p)
        self.f=tuple(map(dy,calendar))
        self.rule=rule
        self.label=label
        self.y=[]
        self.raw=[]
        self.live=0
        self.guards=[0]*6
        self.key=[]
        self.sent=0
        self.rise=0
    def step(self,target):
        j=len(self.y)
        bit=1<<j
        self.raw.append(target)
        y=dy(target)
        self.y.append(y)
        if y<=self.pr:
            self.key.append(-1)
            return 0
        self.rise|=bit
        dl,dh,vl,vh,bl,bh=self.b
        f=self.f
        # Refresh the new guard for already active slots before deciding.
        for i in cert.BITS[self.live]:
            if not g.strict(dl,dh,vl,vh,bh,y,self.y[i],f[i]) and g.timely(dl,vh,bl,self.y[i],f[i],f[j]+g.LAT):
                self.guards[i]|=bit
        if not g.strict(dl,dh,vl,vh,bh,self.pr,y,f[j]):
            self.key.append(-1)
            return 0
        self.live|=bit
        now=0
        for i in cert.BITS[self.rise^bit]:
            if not g.strict(dl,dh,vl,vh,bh,self.y[i],y,f[j]):now|=1<<i
        self.guards[j]=now
        self.key.append(now)
        if j==1 and self.rule!='H' and self.label<2 and self.sent==1:
            self.sent|=bit
            return 1
        if j==2 and self.rule!='H' and self.label>=2 and self.sent.bit_count()==1:
            strong=self.key[1]<0 or not g.strict(dl,dh,vl,vh,bh,y,self.y[1],f[1])
            h=3 if self.rule=='R' else pick.third((*self.key,strong))
            if strong and self.label<2+h:
                self.sent|=bit
                return 1
        plan=bounded.code(j+1,self.sent,self.live,self.guards)
        kind=1
        if not isinstance(plan,bool):
            kind=2
            data=cert.rational((self.box,self.p,self.raw,floats(self.cal)),j+1)
            plan=bounded.finish(data,self.sent,plan)
        if not plan:self.sent|=bit
        return kind

def floats(items):return tuple(map(float,items))
def warm():
    for n in range(1,7):
        for s in range(1<<(n-1)):bounded.incremental(n,s)

def stats(x):
    v=np.asarray(x).ravel()
    return dict(n=len(v),mean_us=v.mean()/1000,p99_us=float(np.quantile(v,.99,method='inverted_cdf'))/1000,max_us=int(v.max())/1000) if v.size else dict(n=0)
def run(out,batches):
    if out.exists():raise FileExistsError(out)
    start=clock()
    warm()
    elapsed=(clock()-start)/1e6
    init=dict(os=platform.system(),python=platform.python_version(),numpy=np.__version__,pre_ms=elapsed,clock='perf_counter_ns')
    if sys.platform=='win32':
        import winreg
        with winreg.OpenKey(winreg.HKEY_LOCAL_MACHINE,r'HARDWARE\DESCRIPTION\System\CentralProcessor\0') as k:
            init['processor']=winreg.QueryValueEx(k,'ProcessorNameString')[0].strip()
    blocks=[]
    series={k:[] for k in 'HRL'}
    for i in range(batches):
        vis,hidden=sim.generate(seed(i))
        box,p,y,f=vis
        draws=np.random.default_rng([seed(i),77091]).integers(0,7,N)
        raw=list(zip(*box,p,*y,*f))
        # Only the initial values and the exogenous calendar are visible at setup.
        logs={}
        for r in range(3):
            rule='HRL'[(r+i)%3]
            ts=np.empty((N,6),np.int64)
            ks=np.empty((N,6),np.int8)
            setup=np.empty(N,np.int64)
            masks=np.empty(N,np.uint8)
            for a,row in enumerate(raw):
                label=int(draws[a])
                t=clock()
                sender=Sender(floats(row[:6]),float(row[6]),floats(row[13:]),rule,label)
                setup[a]=clock()-t
                for j in range(6):
                    t=clock()
                    kind=sender.step(float(row[7+j]))
                    dt=clock()-t
                    ts[a,j]=dt
                    ks[a,j]=kind
                masks[a]=sender.sent
            series[rule].append((setup,ts,ks))
            logs[rule]=dict(sha=digest(masks),joint=int((ks==2).sum()),sends=int(old.POP[masks].sum()),max_ns=int(ts.max()))
        blocks.append(logs)
        if (i+1)%4==0:print('timed',i+1,logs['L'],flush=True)
    result={}
    windows=(np.array([100]*5+[10])[None,:]+35*(np.arange(N*batches)%8)[:,None])*10**6
    for rule,records in series.items():
        init_times,times,types=[np.concatenate(x) for x in zip(*records)]
        out.parent.mkdir(parents=True,exist_ok=True)
        with out.with_name(out.stem+'-'+rule+'.npz').open('xb') as stream:
            np.savez_compressed(stream,setup=init_times,times=times,kinds=types)
        checks=dict(setup=stats(init_times),all=stats(times),inactive=stats(times[types==0]),
            ordinary=stats(times[types==1]),joint=stats(times[types==2]),slot6=stats(times[:,5]),
            slot6first=stats(times[::8,5]),at_least_10ms=int((times>=10**7).sum()),
            missed_service=int((times>=windows).sum()),missed_reserve=int((times>=windows-10**6).sum()),
            rounds=[stats(t) for t in times.T])
        result[rule]=checks
        print(rule,checks['all'],checks['joint'],checks['missed_reserve'],flush=True)
    # New process recommended for the separate memory measurement.
    save(out,dict(metadata=init,batches=blocks,results=result))

def allocated():
    tracemalloc.start()
    warm()
    tracked,peak=tracemalloc.get_traced_memory()
    print('traced table bytes excluding imports',tracked,peak)
if __name__=='__main__':
    if sys.argv[1]=='memory':allocated()
    else:run(Path(sys.argv[1]),int(sys.argv[2]) if len(sys.argv)>2 else 64)
