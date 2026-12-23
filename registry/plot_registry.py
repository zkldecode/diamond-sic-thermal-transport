"""Plot Top, Bridge and Hollow in Fig. 2 from the data in Supplementary Data S1."""
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import FormatStrFormatter
import numpy as np
from matplotlib import rcParams
names=['Top','Bridge','Hollow']
clrs=['#245373','#B35B32','#9A326C']
def render(csv_file,output):
    a=np.loadtxt(csv_file,skiprows=1,delimiter=',',encoding='utf-8-sig')
    assert a.shape==(20,7) and np.isfinite(a).all() and np.all(np.diff(a[:,0])>0)
    x=a[:,0]
    rcParams.update({'font.family':'STIXGeneral','font.size':11.5,'mathtext.fontset':'stix','axes.linewidth':.9,
                     'xtick.direction':'in','ytick.direction':'in','xtick.top':True,'ytick.right':True,
                     'axes.labelsize':12,'xtick.labelsize':11.5,'ytick.labelsize':11.5,
                     'legend.fontsize':10,'legend.frameon':False,'pdf.fonttype':42,'ps.fonttype':42,
                     'axes.unicode_minus':True,'path.simplify':False})
    fig,axes=plt.subplots(1,2,figsize=(8.2,3.7))
    fig.subplots_adjust(left=.105,right=.98,bottom=.19,top=.94,wspace=.33)
    for j,ax in enumerate(axes):
        y=a[:,1+j*3:4+j*3]
        ax.set_xlim(1.04,3.06)
        ax.set_xticks([1.1,1.5,2.0,2.5,3.0])
        ax.xaxis.set_major_formatter(FormatStrFormatter('%.1f'))
        ax.set_xlabel('Interplanar separation (Å)')
        ax.set_ylabel(['Binding energy (J m$^{-2}$)','Normal traction (GPa)'][j])
        ax.text(-.17,.995,'('+'ab'[j]+')',fontsize=14,ha='left',va='bottom',transform=ax.transAxes)
        if j==0:
            ax.set_ylim(-3.55,2.18)
            ax.set_yticks([-3,-2,-1,0,1,2])
            z=ax.inset_axes([.247,.49,.425,.36])
            z.set_xlim(1.4565,1.4635)
            z.set_xticks([1.458,1.462])
            z.set_ylim(-3.23535,-3.23225)
            z.set_yticks([-3.235,-3.233])
        else:
            ax.set_ylim(-51,400)
            ax.set_yticks([0,100,200,300])
            z=ax.inset_axes([.49,.33,.45,.38])
            z.set_xlim(1.455,2.845)
            z.set_xticks([1.6,2.2,2.8])
            z.set_ylim(-39,3)
            z.set_yticks([-30,-15,0])
        z.tick_params(axis='both',labelsize=8.2,length=2,pad=1.5)
        for t in (ax,z):
            for k,nm in enumerate(names):
                width=[1.35,1.30,1.08][k]
                ls=['-',(0,(3.7,1.6)),(0,(0.9,2.25))][k]
                t.plot(x,y[:,k],lw=width,ls=ls,color=clrs[k],
                       marker=['o','x','^'][k],ms=([3.9,3.65,4.4] if t is ax else [3.5,3.6,4.0])[k],
                       mew=.85 if k<2 else .76,markerfacecolor='white' if k==0 else 'none',
                       dash_capstyle='round' if k==2 else 'butt',label=nm,zorder=2+k*.1)
        ax.legend(loc='upper right',handlelength=1.75,borderaxespad=.35,handletextpad=.56)
    assert all(len(ax.lines)==3 and list(ax.lines[2].get_ydata())==list(a[:,3+i*3]) for i,ax in enumerate(axes))
    output=Path(output)
    fig.savefig(output/'Figure_2.pdf',metadata={'CreationDate':None,'Creator':None,'Producer':None})
    fig.savefig(output/'Figure_2.png',dpi=600,metadata={'Software':None})
    plt.close(fig)
if __name__=='__main__':
    folder=Path(__file__).resolve().parent
    render(folder/'Fig2_curves.csv',folder)
