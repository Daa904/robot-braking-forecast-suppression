"""Rebuild the manuscript's third figure from the released tables. Optional Matplotlib."""
from pathlib import Path
import argparse
import csv
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import NullLocator
from statistics import mean
from matplotlib.lines import Line2D

INK,TEAL,RUST='#132E46','#005F64','#B84D1B'
PALE='#DCE4E7'
def data(path):
    with path.open(encoding='utf-8-sig',newline='') as f:
        return list(csv.DictReader(f))

def render(tab,phase,out):
    cfg={'font.family':'Arial','font.size':8.1,'axes.labelpad':2.5,'xtick.labelsize':7.5,
         'ytick.labelsize':7.5,'axes.edgecolor':INK,'axes.labelcolor':INK,
         'text.color':INK,'xtick.color':INK,'ytick.color':INK,'axes.linewidth':.6,
         'xtick.major.width':.5,'ytick.major.width':.5,'xtick.major.size':2.3,
         'ytick.major.size':2.3,'xtick.major.pad':2.4,'ytick.major.pad':2.2,
         'axes.spines.top':False,'axes.spines.right':False,
         'svg.hashsalt':'brake-fig3-v23','svg.fonttype':'path','path.simplify':False}
    with mpl.rc_context(cfg):
        fig=plt.figure(figsize=(7,2.27))
        def axes(x,w,name):
            a=fig.add_axes([x,.214,w,.549])
            a.set_axisbelow(True)
            a.grid(axis='y',lw=.55,color=PALE)
            fig.text(x-.058,.944,name[:3],weight='bold',size=9.2,va='center')
            fig.text(x-.024,.944,name[4:],size=8.9,va='center')
            return a
        def key(a,labels,cols,x=-.05):
            handles=[Line2D([],[],linestyle='None',marker=m,mfc=c if fill else 'white',
                            mec=c,ms=4.4,mew=.9) for m,c,fill in cols]
            a.legend(handles,labels,loc='lower left',bbox_to_anchor=(x,1.04),
                     fontsize=7.4,ncol=2,frameon=False,borderpad=0,handletextpad=.3,
                     columnspacing=1.15,borderaxespad=0,handlelength=1)
        a=axes(.071,.226,'(a) Cost of L relative to H')
        d=data(tab/'differences.csv')
        x=[float(row['sends_per1000']) for row in d]
        y=[float(row['avoided_per_million']) for row in d]
        assert len(x)==64 and min(x)>0 and min(y)>0
        a.scatter(x,y,s=13,edgecolors=TEAL,facecolors='none',lw=.72)
        a.plot(mean(x),mean(y),'s',color=RUST,ms=5.6,mec='white',mew=.65)
        key(a,['Batch','Mean'],[('o',TEAL,0),('s',RUST,1)])
        a.set(xlim=(1,2.75),xticks=[1,1.5,2,2.5],ylim=(0,15),yticks=[0,5,10,15],
              xlabel='Extra sends per 1,000',ylabel='Violations avoided per million')
        b=axes(.405,.227,'(b) Delay under fixed L')
        ticks=[10,20,40,100,250]
        s=data(tab/'tails.csv')
        b.set_yscale('log')
        for pop,c,m,shift in [('all',TEAL,'o',-.08),('active',RUST,'s',.08)]:
            r,=[t for t in s if t['population']==pop and t['rule']=='L']
            b.plot([j+shift for j in range(5)],[float(r[f'gt{k}_per1000']) for k in ticks],
                   m,ms=4.1,mfc=c if pop=='active' else 'white',mec=c,mew=.95)
        b.set(ylim=(.1,55),xlim=(-.48,4.48),xlabel='Delay threshold (ms)',ylabel='Exceedances per 1,000')
        b.set_xticks(range(5),list(map(str,ticks)))
        b.set_yticks([.1,1,10],['0.1','1','10'])
        b.yaxis.set_minor_locator(NullLocator())
        key(b,['All','Active'],[('o',TEAL,0),('s',RUST,1)])
        c=axes(.737,.248,'(c) A 21 ms onset gap')
        s=[r for r in data(phase/'delays.csv') if r['period']=='20']
        assert len(s)==20 and [int(r['phase']) for r in s]==list(range(20))
        for k,col,m,off in [('command_ms',TEAL,'o',-.13),('body1_ms',RUST,'^',.13)]:
            for j,r in enumerate(s):
                value=int(r[k])
                if value>20:c.plot([j+off]*2,[20,value],lw=.85,color=col)
                c.plot(j+off,value,m,ms=3.65,mew=.85,mfc=col if m=='^' else 'white',mec=col)
        c.set(xlim=(-.7,19.7),xticks=[0,5,10,15,19],ylim=(18.4,42.2),yticks=[20,25,30,35,40],
              xlabel='Control phase (ms)',ylabel='Measured gap (ms)')
        key(c,['Command','Speed drop'],[('o',TEAL,0),('^',RUST,1)],-.08)
        out.mkdir(parents=True,exist_ok=True)
        fig.savefig(out/'premium-en.svg',metadata={'Date':None,'Creator':'Matplotlib'})
        fig.savefig(out/'premium-en.png',dpi=600,metadata={'Software':'Matplotlib'})
        plt.close(fig)

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for key in ['tables','phase','output']:p.add_argument(key,type=Path)
    args=p.parse_args()
    render(args.tables,args.phase,args.output)
