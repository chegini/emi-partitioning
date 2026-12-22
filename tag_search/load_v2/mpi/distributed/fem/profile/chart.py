# SPDX-License-Identifier: Apache-2.0
"""Draw paired changes relative to PT-SCOTCH. Use existing results only."""
import sys
from pathlib import Path
from PIL import Image,ImageDraw,ImageFont
from search import read

def draw(folder,path):
    data=read(folder/'comparison.csv')
    med=read(folder/'medians.csv')
    ink='#102f41'
    muted='#445f70'
    line='#c6d6de'
    green='#006655'
    rust='#924224'
    paper=Image.new('RGB',(2020,630+len(data)*57),'white')
    d=ImageDraw.Draw(paper)
    def label(x,y,t,size=25,b=False,c=ink,anchor='lm'):
        font=ImageFont.truetype('/System/Library/Fonts/Supplemental/Arial'+(' Bold' if b else '')+'.ttf',size)
        d.text((x,y),t,font=font,fill=c,anchor=anchor)
    label(52,57,'EMI partitioning with PETSc rank profiles',49,True)
    label(53,119,'Change relative to PT-SCOTCH   /   10 MPI ranks on one host   /   Two 10 µs steps',29,False,muted)
    label(1958,60,'Lower',26,True,green,'rm')
    label(1958,110,'Higher',26,True,rust,'rm')
    start=412
    width=195
    cols=[('peak_fine','Fine NNZ'),('peak_extra','Coarse + P'),('peak_work_s','Work*'),
          ('mean_wait_s','MPI wait'),('payload_MiB','Payload'),('iterations','Iterations'),
          ('peak_MiB','Peak RSS'),('seconds','Wall time')]
    for lo,hi,title in [(0,4,'Instrumented solves'),(4,8,'Separate runs without instrumentation')]:
        x=start+lo*width
        d.rectangle((x,169,start+hi*width-6,218),fill=ink)
        label(x+12,194,title,26,True,'white')
    label(52,257,'Mesh',26,True)
    label(228,257,'Solver',26,True)
    for i,(_,t) in enumerate(cols):
        label(start+width*(i+.5),257,t,25,True,ink,'mm')
    y=289
    for j,row in enumerate(data+med):
        summary=j>=len(data)
        if j==len(data):
            y+=20
        if summary or row['case']=='p1':
            d.line((52,y,1965,y),fill=line,width=2)
            label(52,y+28,'Median' if summary else row['mesh'].upper(),25,True)
        label(228,y+28,{'p1':'P1','adaptive':'Adaptive P2','overall':'All cases'}[row['case']],24,summary)
        for i,(k,t) in enumerate(cols):
            x=start+width*i
            v=float(row[k])
            color=(14,154,127) if v<0 else (214,94,32)
            strength=min(.46,abs(v)*.021)
            bg=tuple(round(251*(1-strength)+c*strength) for c in color)
            d.rectangle((x,y+3,x+width-6,y+54),fill=bg)
            txt=f'{v:+.2f}%'.replace('-','−') if abs(v)>=.005 else '0.00%'
            label(x+width/2,y+29,txt,26,summary,ink if abs(v)<.5 else (green if v<0 else rust),'mm')
        y+=57
    y+=35
    for t in ('Fine NNZ and Coarse + P are rank maxima for the GAMG fine operator and for all coarser operators plus interpolation.',
              '* Work estimates the maximum solve time outside timed MPI calls. MPI wait is the rank mean in MPI_Wait* and includes progress.',
              'Peak RSS is the largest rank peak. Wall time includes setup and output. Short runs give preliminary timings only.'):
        label(52,y,t,24,False,muted)
        y+=39
    paper.crop((0,0,paper.width,y+12)).save(path)

if __name__=='__main__':
    draw(Path(sys.argv[1]),sys.argv[2])
