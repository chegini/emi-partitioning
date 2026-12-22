# SPDX-License-Identifier: Apache-2.0
"""Draw the local PETSc comparison from the CSV with Pillow."""
from pathlib import Path
import csv
import sys
from PIL import Image, ImageDraw, ImageFont

NAVY, MUTED, LINE = "#102f45", "#48647a", "#cbdce5"
TEAL, ORANGE = "#00796c", "#b74721"
image = Image.new("RGB",(1850,1210),"white")
draw = ImageDraw.Draw(image)


def text(x,y,value,size=26,color=NAVY,bold=False,anchor="lm"):
    name = "Arial Bold.ttf" if bold else "Arial.ttf"
    font = ImageFont.truetype(str(Path("/System/Library/Fonts/Supplemental")/name), size)
    draw.text((x,y),value,font=font,fill=color,anchor=anchor)


def load(path):
    with open(path) as f:
        return {(r["mesh"],r["case"],r["version"]):r for r in csv.DictReader(f)}


rows,peers = map(load,sys.argv[1:3])
text(48,57,"EMI communication relative to PT-SCOTCH",50,bold=True)
text(48,118,"PETSc   /   10 MPI ranks on one host   /   one run per map and method   /   matrix-free adaptive P2",28,MUTED)
text(48,173,"−  Less traffic",26,TEAL,True)
text(265,173,"+  More traffic",26,ORANGE,True)
text(532,173,"Independent starts from ParMETIS. Hybrid refines the PT-SCOTCH map.",25,MUTED)

meshes = ["rizzo","robin","kermit","gonzo","animal","rmtest"]
keys = ("payload_MiB_pct","messages_pct")
values = [abs(float(r[k])) for d in (rows,peers) for r in d.values() for k in keys if r[k]]
scale = 109/max(max(values),1)


def cell(x,y,entry,key):
    if not entry or not entry[key] or entry.get("valid","True")!="True":
        text(x+251,y,"unverified",22,MUTED,anchor="rm")
        return
    v = float(entry[key])
    c = TEAL if v<0 else ORANGE if v>0 else MUTED
    draw.line((x,y-18,x,y+18),LINE,2)
    if v!=0:
        end = x+(1 if v>0 else -1)*max(2,round(scale*abs(v)))
        draw.rectangle((min(x,end),y-9,max(x,end),y+9),fill=c)
    label = f"{v:+.2f}%" if abs(v)>=0.005 else f"{v:+.3f}%" if v else "0.00%"
    text(x+251,y,label.replace("-","−"),25,c,True,"rm")


for i,version in enumerate(("independent","hybrid")):
    y = 247+403*i
    text(48,y,("Independent","Hybrid")[i],32,NAVY,True)
    for j,key in enumerate(keys):
        for k,case in enumerate(("p1","adaptive")):
            x = 363+385*(j*2+k)
            label = ("P1","Adaptive P2")[k]+("  ·  payload","  ·  messages")[j]
            text(x+70,y,label,25,MUTED,True,"mm")
    draw.line((48,y+31,1800,y+31),LINE,2)
    for m,mesh in enumerate(meshes):
        top = y+57+48*m
        if m%2:
            draw.rectangle((48,top-23,1800,top+23),fill="#f3f7fa")
        text(56,top,mesh.upper(),24,NAVY,True)
        for j,key in enumerate(keys):
            for k,case in enumerate(("p1","adaptive")):
                cell(363+385*(j*2+k),top,rows.get((mesh,case,version)),key)

text(48,1024,"GONZO follow-up   /   independent search with rank-pair cost",27,NAVY,True)
for j,key in enumerate(keys):
    for k,case in enumerate(("p1","adaptive")):
        cell(363+385*(j*2+k),1069,peers.get(("gonzo",case,"independent")),key)
text(56,1069,"GONZO",24,NAVY,True)
draw.line((48,1103,1800,1103),LINE,2)
text(48,1135,"RIZZO, ROBIN and KERMIT used 10 steps. GONZO, ANIMAL and RMTEST used 2 steps. Each step lasted 10 µs.",24,MUTED)
text(48,1176,"PETSc logged bytes and message counts include setup and output. These measurements do not quantify network latency.",24,MUTED)
image.save(sys.argv[3])
