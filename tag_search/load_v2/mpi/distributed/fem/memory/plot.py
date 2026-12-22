# SPDX-License-Identifier: Apache-2.0
"""Plot paired peak RSS ranges, comparing the new map with two baselines."""
import argparse
from pathlib import Path
from PIL import Image, ImageDraw, ImageFont
from calibrate import read


def plot(folder, path):
    rows = read(folder/'comparison.csv')
    trials = read(folder/'paired.csv')
    medians = read(folder/'standard.csv')
    meshes = list(dict.fromkeys(r['mesh'] for r in rows))
    height = 580+len(meshes)*162
    img = Image.new('RGB',(2020,height),'white')
    d = ImageDraw.Draw(img)
    ink,muted,teal,rust = '#103347','#476676','#006857','#a03d1d'
    def text(x,y,label,size=27,bold=False,color=ink,anchor='lm'):
        f = '/System/Library/Fonts/Supplemental/Arial'+(' Bold' if bold else '')+'.ttf'
        d.text((x,y),label,font=ImageFont.truetype(f,size),fill=color,anchor=anchor)
    text(42,59,'Peak memory per MPI rank after memory-aware refinement',49,True)
    text(44,118,'PETSc   /   10 ranks on one host   /   Two 10 µs steps   /   Three paired trials per case',30,False,muted)
    text(43,240,'Mesh',26,True)
    text(210,240,'Solver',26,True)
    xmax = max(abs(float(r['peak_MiB'])) for r in trials)
    bound = max(2,2*int(1+xmax/2))
    for start,base,title,color in [(415,'ptscotch','Relative to PT-SCOTCH',ink),
                                    (1205,'front','Relative to the previous P1 pilot map',teal)]:
        d.rectangle((start,162,start+755,215),fill=color)
        text(start+377,188,title,30,True,'white','mm')
        def pos(val):
            return start+302+val*274/bound
        for sign in (-1,0,1):
            text(pos(sign*bound),245,f'{sign*bound:+d}%' if sign else '0%',23,True,muted,'mm')
        text(start+743,245,'Median',23,True,muted,'rm')
        y = 273
        for mesh in meshes+['Median']:
            summary = mesh=='Median'
            if summary:
                y+=17
            if start==415:
                d.line((43,y,1960,y),fill=muted if summary else '#bfd0d9',width=2)
            for i,case in enumerate(('p1','adaptive')):
                mid = y+40
                if start==415:
                    if not i:
                        text(43,mid,mesh if summary else mesh.upper(),26,True)
                    text(210,mid,('P1*' if mesh=='rmtest' else 'P1') if i==0 else 'Adaptive P2',26,summary)
                def extract(data):
                    return [float(r['peak_MiB']) for r in data if r.get('mesh',mesh)==mesh
                            and r['case']==case and r['base']==base]
                val, = extract(medians if summary else rows)
                col = teal if val<0 else rust if val>0 else muted
                d.line((pos(-bound),mid,pos(bound),mid),fill='#e8eef0',width=2)
                d.line((pos(0),y+3,pos(0),y+78),fill='#98aeb8',width=3)
                if not summary:
                    samples = extract(trials)
                    d.line((pos(min(samples)),mid,pos(max(samples)),mid),fill=muted,width=4)
                    for x in samples:
                        d.ellipse((pos(x)-7,mid-7,pos(x)+7,mid+7),fill='white',outline=muted,width=3)
                x = pos(val)
                d.polygon([(x,mid-13),(x+13,mid),(x,mid+13),(x-13,mid)],fill=col)
                text(start+743,mid,f'{val:+.2f}%'.replace('-','−'),28,True,col,'rm')
                y+=81
    text(43,height-73,'Each line spans the three paired changes in maximum rank RSS. Diamonds mark medians. Negative values mean lower memory.',26,False,muted)
    text(43,height-31,'* RMTEST P1 used a tighter CG tolerance for all three maps and is excluded from the summary. Ranges show observed variability.',25,False,muted)
    img.save(path)


if __name__=='__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('folder',type=Path)
    p.add_argument('output',type=Path)
    args = p.parse_args()
    plot(args.folder,args.output)
