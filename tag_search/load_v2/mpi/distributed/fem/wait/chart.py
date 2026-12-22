# SPDX-License-Identifier: Apache-2.0
"""Create a comparison chart from the paired percentage changes."""
from pathlib import Path
import sys
from PIL import Image, ImageDraw, ImageFont
from report import CASES, MODES, read


def plot(result, dest):
    changes=read(result/'comparison.csv')
    medians=read(result/'medians.csv')
    ink,muted,teal,rust='#103347','#476676','#006857','#9e3616'
    paper=Image.new('RGB',(1920,1410),'white')
    d=ImageDraw.Draw(paper)
    def label(x,y,t,size=27,bold=False,color=ink,anchor='lm'):
        path='/System/Library/Fonts/Supplemental/Arial'+(' Bold' if bold else '')+'.ttf'
        d.text((x,y),t,font=ImageFont.truetype(path,size),fill=color,anchor=anchor)
    label(54,61,'MPI waiting time after EMI partition refinement',49,True)
    label(54,124,'PETSc    /    10 ranks on one host    /    Two 10 µs steps    /    Median paired changes',29,False,muted)
    label(1848,55,'Lower',26,True,teal,'rm')
    label(1848,100,'Higher',26,True,rust,'rm')
    columns=('mean_wait_s','peak_wait_s','peak_solve_s','payload_MiB')
    label(55,254,'Mesh',26,True)
    label(218,254,'Solver',26,True)
    for start,base in [(411,'Previous map'),(1149,'PT-SCOTCH')]:
        d.rectangle((start,168,start+709,220),fill=ink)
        label(start+354,194,'New map vs '+base,29,True,'white','mm')
        for i,k in enumerate(('Mean wait','Peak wait','Solve time','Payload')):
            label(start+89+i*178,255,k,25,True,ink,'mm')
    y=289
    for m in [*CASES,'Median']:
        summary=m=='Median'
        if summary:
            y+=20
        d.line((54,y,1858,y),fill=muted if summary else '#bdd2dc',width=2)
        for j,c in enumerate((*MODES,'all') if summary else MODES):
            if j==0 or summary:
                label(54,y+28,m if summary else m.upper(),25,True)
            label(218,y+28,{'p1':'P1','adaptive':'Adaptive P2','all':'All cases'}[c],25,summary)
            for x,base in ((411,'profiled'),(1149,'ptscotch')):
                r,=[r for r in (medians if summary else changes) if r.get('mesh',m)==m
                    and r['case']==c and r['version']=='wait' and r['base']==base]
                for i,k in enumerate(columns):
                    v=float(r[k])
                    weight=min(.50,abs(v)*.021)
                    tint=(18,158,139) if v<0 else (218,96,44)
                    shade=tuple(round(250*(1-weight)+a*weight) for a in tint)
                    d.rectangle((x+178*i,y+3,x+178*i+175,y+54),fill=shade)
                    t=f'{v:+.2f}%'.replace('-','−') if abs(v)>=.005 else '0.00%'
                    label(x+89+178*i,y+29,t,26,summary,ink if abs(v)<.5 else (teal if v<0 else rust),'mm')
            y+=57
    y+=40
    for t in ('Mean and peak wait are the rank average and maximum time in MPI_Wait* during the two solves, including MPI progress.',
              'Solve time is the slowest rank’s cumulative time in those solves. PETSc payload includes setup and output.',
              'RIZZO, ROBIN and KERMIT have three matched trials each. GONZO, ANIMAL and RMTEST have one. All runs used the profiler.'):
        label(54,y,t,24,False,muted)
        y+=41
    paper.crop((0,0,paper.width,y+12)).save(dest)


if __name__=='__main__':
    plot(Path(sys.argv[1]),sys.argv[2])
