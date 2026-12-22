# SPDX-License-Identifier: Apache-2.0
"""Plot observed changes. Identical maps have no attributed pilot effect."""
import sys
from pathlib import Path
from PIL import Image,ImageDraw,ImageFont
from report import CASES, MODES, read


def plot(folder,output):
    changes=read(folder/'comparison.csv')
    medians=read(folder/'medians.csv')
    ink,muted,teal,rust='#103347','#476676','#006857','#9e3616'
    paper=Image.new('RGB',(2020,1510),'white')
    d=ImageDraw.Draw(paper)
    def label(x,y,t,size=27,bold=False,color=ink,anchor='lm'):
        path='/System/Library/Fonts/Supplemental/Arial'+(' Bold' if bold else '')+'.ttf'
        d.text((x,y),t,font=ImageFont.truetype(path,size),fill=color,anchor=anchor)
    label(51,60,'Automatic EMI partition selection and the P1 pilot',50,True)
    label(52,123,'PETSc    /    10 ranks on one host    /    Two 10 µs steps    /    Median paired changes',30,False,muted)
    label(1958,55,'Lower',26,True,teal,'rm')
    label(1958,102,'Higher',26,True,rust,'rm')
    columns=('mean_wait_s','peak_solve_s','peak_MiB','payload_MiB')
    label(52,254,'Mesh',26,True)
    label(219,254,'Solver',26,True)
    for start,title,color in [(418,'Automatic vs PT-SCOTCH',ink),(1203,'With P1 pilot vs automatic',teal)]:
        d.rectangle((start,168,start+756,220),fill=color)
        label(start+378,194,title,30,True,'white','mm')
        for i,k in enumerate(('Mean wait','Solve time','Peak RSS','Payload')):
            label(start+95+i*190,255,k,25,True,ink,'mm')
    y=289
    for m in [*CASES,'Median']:
        summary=m=='Median'
        if summary:
            y+=20
        d.line((52,y,1960,y),fill=muted if summary else '#bdd2dc',width=2)
        for j,c in enumerate((*MODES,'all') if summary else MODES):
            if j==0 or summary:
                label(52,y+28,m if summary else m.upper(),25,True)
            label(219,y+28,{'p1':'P1','adaptive':'Adaptive P2','all':'All cases'}[c],25,summary)
            for x,method,base in ((418,'static','ptscotch'),(1203,'front','static')):
                r,=[r for r in (medians if summary else changes) if r.get('mesh',m)==m
                    and r['case']==c and r['version']==method and r['base']==base]
                if not summary and base=='static' and r['pilot_changed_map']=='False':
                    d.rectangle((x,y+3,x+756,y+54),fill='#f2f6f7')
                    label(x+378,y+28,'Same partition',24,False,muted,'mm')
                    continue
                for i,k in enumerate(columns):
                    v=float(r[k])
                    weight=min(.50,abs(v)*.021)
                    tint=(18,158,139) if v<0 else (218,96,44)
                    shade=tuple(round(250*(1-weight)+a*weight) for a in tint)
                    d.rectangle((x+190*i,y+3,x+190*i+186,y+54),fill=shade)
                    t=f'{v:+.2f}%'.replace('-','−') if abs(v)>=.005 else '0.00%'
                    label(x+95+190*i,y+29,t,26,summary,ink if abs(v)<.5 else (teal if v<0 else rust),'mm')
            y+=57
    y+=39
    for t in ('Left medians include six meshes. Right medians include only the three whose partitions changed with the pilot.',
              'Solve time is the maximum across ranks for both time-step solves combined. Peak RSS is the largest rank high-water mark.',
              'RIZZO, ROBIN and KERMIT have three matched trials each. Larger meshes have one. Pilot and search costs are excluded.'):
        label(52,y,t,24,False,muted)
        y+=41
    paper.crop((0,0,paper.width,y+12)).save(output)


if __name__=='__main__':
    plot(Path(sys.argv[1]),sys.argv[2])
