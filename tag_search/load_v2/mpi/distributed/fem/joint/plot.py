# SPDX-License-Identifier: Apache-2.0
"""Render paired medians and ranges from the benchmark summary with Pillow."""
from pathlib import Path
import csv
import sys
from PIL import Image, ImageDraw, ImageFont

NAVY, MUTED, LINE = "#102f45", "#48647a", "#cbdce5"
TEAL, ORANGE = "#00796c", "#b74721"
image=Image.new("RGB",(1940,1220),"white")
draw=ImageDraw.Draw(image)


def text(x,y,value,size=26,color=NAVY,bold=False,anchor="lm"):
    name = "Arial Bold.ttf" if bold else "Arial.ttf"
    font = ImageFont.truetype(str(Path("/System/Library/Fonts/Supplemental")/name), size)
    draw.text((x,y),value,font=font,fill=color,anchor=anchor)


def pct(v):
    return (f"{v:+.2f}%" if v else "0.00%").replace("-","−")


with open(sys.argv[1]) as f:
    rows=list(csv.DictReader(f))
text(44,55,"EMI partitioning compared with PT-SCOTCH",49,bold=True)
text(44,115,"Joint search   /   PETSc   /   10 MPI ranks on one host   /   paired changes relative to the control",28,MUTED)
text(44,172,"−  Lower",26,TEAL,True)
text(213,172,"+  Higher",26,ORANGE,True)
text(405,172,"Points show medians. Lines show the observed minimum and maximum across repeats.",26,MUTED)
keys=["payload_MiB","messages","iterations","peak_MiB","seconds"]
scale=113/max(10,max(abs(float(v)) for r in rows for k,v in r.items() if k.endswith(("_low","_high","_pct"))))
for i,case in enumerate(("p1","adaptive")):
    y=247+i*432
    text(44,y,("P1","Adaptive P2")[i],30,bold=True)
    for j,title in enumerate(["Payload","Messages","Iterations","Peak RSS / rank","Runtime"]):
        text(414+328*j,y,title,26,MUTED,True,"mm")
    draw.line((44,y+30,1896,y+30),LINE,2)
    for m,r in enumerate(q for q in rows if q["case"]==case):
        top=y+61+54*m
        if m%2:
            draw.rectangle((44,top-26,1896,top+26),fill="#f3f7fa")
        text(52,top,r["mesh"].upper(),24,NAVY,True)
        for j,key in enumerate(keys):
            x=350+328*j
            v=float(r[key+"_pct"])
            c=TEAL if v<0 else ORANGE if v>0 else MUTED
            a=x+scale*float(r.get(key+"_low",v))
            b=x+scale*float(r.get(key+"_high",v))
            draw.line((x,top-17,x,top+17),LINE,2)
            if a!=b:
                draw.line((a,top,b,top),MUTED,3)
                for end in (a,b):
                    draw.line((end,top-6,end,top+6),MUTED,2)
            point=x+scale*v
            draw.ellipse((point-6,top-6,point+6,top+6),fill=c)
            text(x+207,top,pct(v),23,c,True,"rm")
draw.line((44,1067,1896,1067),LINE,2)
text(44,1100,"RIZZO, ROBIN and KERMIT used 10 steps. GONZO, ANIMAL and RMTEST used 2 steps. Each step lasted 10 µs.",24,MUTED)
text(44,1143,"Three pairs per method on the first four meshes and two on the last two. Adaptive P2 used matrix-free quadratic contributions.",24,MUTED)
text(44,1185,"RSS and runtime include setup and output. PETSc counters cover logged traffic. Timings exclude generating the partition.",24,MUTED)
image.save(sys.argv[2])
