"""Render the reference study. Narrative statements refer to the bundled protocol."""
from pathlib import Path
import sys
import textwrap
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.lines import Line2D
from matplotlib.transforms import Bbox
from shearwave.statistics import read,subset

navy,green,red,purple,grey='#172B3E','#006C94','#C84721','#7253A1','#5F7282'
colors=[green,red,purple]
plt.rcParams.update({'font.size':9,'axes.spines.top':False,'axes.spines.right':False,
    'axes.edgecolor':'#bbc9cd','axes.grid':True,'grid.alpha':.2,'axes.axisbelow':True,
    'xtick.color':grey,'ytick.color':grey,'text.color':navy,'axes.labelcolor':navy,
    'legend.frameon':False,'legend.fontsize':8,'pdf.fonttype':42,'axes.titleweight':'bold'})

def page(pdf,out,num,name,title,lead,draw,notes):
    f=plt.figure(figsize=(8.5,11))
    def label(x,y,string,size,col=navy,bold=False):
        f.text(x,y,string,va='top',fontsize=size,color=col,weight='bold' if bold else 'normal')
    label(.08,.953,'SHEARWAVE    /    WAVE PHYSICS',9,green,True)
    label(.735,.953,'STUDY    /    0'+str(num),9,green,True)
    f.add_artist(Line2D([.08,.92],[.925,.925],color=green,lw=1))
    label(.08,.893,title,22,navy,True)
    label(.08,.835,textwrap.fill(lead,88),10.5,grey)
    axes=[f.add_axes([x,.50,.335,.225]) for x in [.123,.583]]
    draw(*axes)
    for ax in axes:
        ax.title.set_size(10)
        ax.tick_params(labelsize=8)
    for i,(head,paragraph) in enumerate(notes):
        y=.415-i*.115
        label(.08,y,head,11,green,True)
        label(.08,y-.027,textwrap.fill(paragraph,96),9.7)
    label(.08,.05,'AI-assisted numerical study    /    Synthetic periodic composites',8,grey)
    label(.846,.05,f'{num}    /    7',8,green,True)
    f.savefig(out/(name+'.png'),dpi=195,bbox_inches=Bbox.from_extents(.015,4.69,8.48,8.35))
    pdf.savefig(f)
    plt.close(f)

def run(out):
    energy=read(out,'energy')
    eff=read(out,'effects')
    win=read(out,'windows')
    rep=read(out,'replication')
    refine=read(out,'refine')
    modes=read(out,'modes')
    layouts=['aligned','shifted']
    def fields(a,b):
        for ax,k in zip((a,b),layouts):
            with np.load(out/'fields'/f'{k}_104.npz') as f:
                ax.grid(False)
                ax.imshow(f['u'][31],origin='lower',extent=(96,352,0,128),vmin=-.75,vmax=.75,
                          cmap='RdBu_r',interpolation='none',aspect='auto')
                ax.contour(np.arange(96,352)+.5,np.arange(128)+.5,f['mu'],levels=[.625],linewidths=.45,colors=navy)
            ax.axvline(264,ls='--',c=green,lw=1)
            ax.set_title(k.title()+' columns')
            ax.set(xlabel='Longitudinal position',ylabel='Transverse position')
    def timing(a,b):
        for w,c in zip([16,24,36],colors):
            p=subset(win,wave=w)
            a.plot(p['stop'],p['difference'],marker='o',ms=4,c=c,label=f'λ = {w}')
            a.fill_between(p['stop'],p['lower'],p['upper'],color=c,alpha=.15)
        a.axhline(0,c=grey,ls='--',lw=1)
        a.set(xlabel='End of observation',ylabel='Shifted minus aligned',ylim=(-.46,.16))
        a.legend(loc='lower center',ncol=3,fontsize=6.7,columnspacing=.8,handlelength=1.)
        a.set_title('Downstream energy difference')
        for k,c in zip(layouts,colors):
            g=subset(energy,wave=36,layout=k)
            b.plot(np.arange(0,261,5),g['right'].reshape(-1,53).mean(0),c=c,label=k.title())
        b.set(xlim=(145,260),xlabel='Time',ylabel='Downstream energy fraction')
        b.legend()
        b.set_title('Long carrier wavelength')
    def confirm(a,b):
        d=rep['difference'].reshape(-1,2)
        for row in d:
            a.plot([0,1],row,color=green,alpha=.38,lw=1)
        a.plot([0,1],d.mean(0),color=red,marker='o',lw=3)
        a.set(xticks=[0,1],xticklabels=['200','260'],xlabel='Observation time',ylabel='Shifted minus aligned')
        a.axhline(0,c=grey,ls='--',lw=1)
        a.set_title('24 new pairs')
        b.bar(np.arange(24),np.sort(d[:,1]-d[:,0]),color=green)
        b.axhline(0,c=grey,lw=1)
        b.set(xlabel='Ordered pair index',ylabel='Late minus early contrast')
        b.set_title('Within-pair change')
    def budget(a,b):
        for ax,k in zip([a,b],layouts):
            d=subset(energy,layout=k,wave=24)
            vals=[d[col].reshape(-1,53).mean(0) for col in ['left','slab','right']]
            ax.stackplot(np.arange(0,261,5),*vals,labels=['Left','Slab','Right'],colors=['#b6c9d5','#efaf7f',green])
            ax.set(xlabel='Time',ylabel='Fraction of initial energy',xlim=(0,260),ylim=(0,1.01))
            ax.set_title(k.title()+'   /   λ = 24')
            ax.legend(loc='lower left',facecolor='white',frameon=True,framealpha=.92)
    def receiver(a,b):
        for ax,metric,name in [(a,'coherent','Plane-averaged receiver'),(b,'centroid','Arrival centroid')]:
            d=subset(eff,metric=metric)
            for k,c in zip(layouts,colors):
                ax.plot(d['wave'],d[k],marker='o',c=c,label=k.title())
            ax.set(xticks=[16,24,36],xlabel='Carrier wavelength',ylabel='Normalized squared velocity' if ax==a else 'Time')
            ax.set_title(name)
            ax.legend()
    def angular(a,b):
        for k,c in zip(layouts,colors):
            d=subset(modes,layout=k)['fraction'].reshape(8,65)
            a.plot(np.arange(10),d.mean(0)[:10],marker='o',c=c,label=k.title(),ms=4)
            b.plot(np.arange(100,108),d[:,0],marker='o',c=c,label=k.title(),ms=4)
        a.legend()
        a.set(xlabel='Absolute transverse index',ylabel='Mean fraction of signal')
        b.set(xlabel='Seed',ylabel='Coherent share')
        a.set_title('Receiver modes at λ = 24')
        b.set_title('Zero mode by realization')
    def refinement(a,b):
        for ax,m,header in [(a,'right','Downstream fraction'),(b,'share','Coherent share')]:
            for j,seed in enumerate((100,101)):
                for k,c in zip(layouts,colors):
                    p=subset(refine,seed=seed,layout=k)
                    ax.plot([0,1,2],p[m],marker='o',ms=4,c=c,ls=['-','--'][j],label=k.title() if j==0 else None)
            ax.set(xticks=[0,1,2],xticklabels=['Base','Half dt','Half h'],ylabel='Fraction',ylim=(.1,.60))
            ax.set_title(header)
            ax.legend(ncol=2)
    with PdfPages(out/'ShearWave_Study.pdf',metadata={'Title':'When the observation window changes the answer'}) as pdf:
        def emit(*args):
            page(pdf,out,*args)
        emit(1,'wavefields','Where does a scattered pulse go?',
             'Two strips contain the same 24 soft inclusions. Sliding whole columns vertically changes how an incoming shear pulse spreads and when its energy reaches the far side.',fields,[
             ('Read the wavefronts','Red and blue denote opposite signs of out-of-plane displacement on the same scale, clipped at ±0.75. The outlined disks are one quarter as stiff as the matrix. The dashed line marks a receiver at x = 264. Both images show seed 104 at time 155.'),
             ('A matched geometry experiment','Six columns contain four disks each. The aligned strip repeats one set of heights. In its paired strip, five columns receive independent cyclic shifts. Each longitudinal slice still contains the same number of soft grid cells.'),
             ('Why timing matters','At the longest carrier wavelength the layout with more downstream energy at time 200 has less on average at time 260. An independent test on 24 more pairs reproduces the reversal. The result concerns a finite observation window in a lossless model.')])
        emit(2,'timing','The ranking changes with time',
             'The first sweep uses 16 matched pairs at each of three wavelengths. Downstream energy is measured to the right of x = 246. The shaded ranges are pointwise 95% bootstrap intervals.',timing,[
             ('Short wavelengths','At wavelength 16 the shifted mean trails the aligned mean by 27.7 percentage points at time 260. At wavelength 24 the difference is 13.7 points. The sign remains negative across all four sampled end times at these wavelengths.'),
             ('Long wavelengths','At wavelength 36 the shifted layout leads by 6.67 points at time 200. The advantage declines to 1.57 points at time 220. The estimate is negative by time 240, and the shifted mean trails by 2.80 points at time 260.'),
             ('How precise is the reversal?','Intervals at 220 and 240 include zero. The data support a change between the early and late gates without fixing an exact time of equality. The two endpoints and wavelength 36 were selected for a fresh-seed replication.')])
        emit(3,'repeat','A second test on fresh geometries',
             'Each thin line connects two measurements for one new pair. The heavy line is the average. The right panel orders the changes from the most negative to the least negative.',confirm,[
             ('The endpoint means reverse again','On seeds 600 through 623 the shifted layout leads by 5.87 percentage points early and trails by 3.40 points late. The respective paired intervals are 3.64 to 8.11 and −5.06 to −1.78 points.'),
             ('A change in the average is not universal','Sixteen of the 24 pairs actually cross from positive to negative. All 24 move downward. The mean within-pair change is −9.27 points with a 95% interval of −10.77 to −7.75 points. Each bootstrap draw preserves the two observations within a pair.'),
             ('What was held fixed','The observation times, pulse, boundary conditions, inclusion modulus and numerical grid are unchanged. This checks sampling variability under the same model. It does not validate the model against a measured ultrasonic response.')])
        emit(4,'balance','Energy stays in the calculation',
             'The left, slab and right zones partition the strip. We assign half of each interface bond energy to each neighboring cell. The curves use the leapfrog half-step energy.',budget,[
             ('Account for the missing downstream signal','At wavelength 24 the shifted layout has 13.65 points less downstream energy at the last sample. About 8.11 points remain inside the slab and 5.54 points appear on the incident side, relative to the aligned case.'),
             ('The balance is a numerical check','The solver uses conservative face fluxes and a cross-time elastic energy. The largest normalized energy drift in the main sweep is below 2 × 10⁻¹⁵. This tests the discrete balance. It cannot determine whether the grid resolves all features of a scattered wave.'),
             ('Avoid interpreting a delay as absorption','The model contains no damping. A pulse can scatter backward or remain inside the inclusion region at the last observation. A longer experiment would need a larger longitudinal domain or an explicit treatment of returning waves.')])
        emit(5,'receiver','What does a line receiver measure?',
             'Averaging velocities across the strip before squaring suppresses out-of-phase components. Squaring before averaging retains them. The two receiver statistics answer different questions.',receiver,[
             ('A strong wavelength dependence','At wavelength 16 the coherent response falls from 0.172 to 0.016 after shifting columns. At wavelength 36 it increases from 0.293 to 0.360. Values are normalized by the squared-velocity integral of a clean strip with the same pulse.'),
             ('Arrival times depend on the window','The intensity-weighted time centroid shifts later by 29.0 time units at wavelength 16 and by 12.9 at wavelength 24. At wavelength 36 it moves earlier by 5.3. The pulse has finite bandwidth and the late coda is truncated.'),
             ('A receiver is not a flux meter','Velocity alone does not give the signed power through a plane. That calculation would also require shear traction. The study reports a receiver proxy separately from the downstream energy stored in the full simulated domain.')])
        emit(6,'modes','Resolve the transverse modes',
             'The 16 archived histories provide full line traces for eight matched pairs at wavelength 24. The discrete Fourier transform separates the uniform component from transverse fluctuations.',angular,[
             ('One check from two calculations','The fraction of receiver power in the zero transverse mode equals the coherent share computed directly in real space. The audit checks this equality for every archived trace and counts positive and negative modes exactly once.'),
             ('Redistribution across the line','For these eight pairs, the zero mode holds 30.3% of the aligned signal and 24.7% of the shifted signal on average. Mode five increases from 2.5% to 7.5%. Only indices zero through nine are plotted. The saved table retains all 65 nonnegative indices.'),
             ('The archive is a subset','The full 16-pair screen gives a shifted coherent share of 19.6%. Restricting attention to the eight stored pairs changes the estimate. Use the screen for group comparisons and the stored fields for spatial diagnostics.')])
        emit(7,'resolution','Distinguish grid errors from sampling',
             'Two matched pairs at wavelength 24 are rerun with a smaller time step and then a finer spatial grid. Solid lines mark seed 100 and dashed lines seed 101.',refinement,[
             ('Isolate the time step','On the original grid, reducing the time step from 0.50 to 0.25 changes the final right-side energy by less than 0.001 in all four devices. This comparison uses the same cell mask.'),
             ('A finer grid also changes the represented boundary','At fixed time step 0.25, halving the grid spacing changes total rasterized disk area from 1,920 to 1,896. The downstream ranking remains intact for these two pairs. The coherent share responds more strongly than the regional energy.'),
             ('What remains open','These checks cover a small subset at one wavelength. A follow-up should refine the wavelength-36 replication, extend the time window with a longer strip and measure signed flux. The repository includes the equations, data dictionary and regeneration scripts.')])
if __name__=='__main__':
    run(Path(sys.argv[1] if len(sys.argv)>1 else 'results'))
