# SPDX-License-Identifier: Apache-2.0
from tables import *
from reportlab.pdfgen import canvas
from reportlab.lib.colors import HexColor
from pypdf import PdfReader,PdfWriter
import io
out=here/'results'
tmp=here/'tmp/pdfs';tmp.mkdir(parents=True,exist_ok=True)
dest=here/'output/pdf';dest.mkdir(parents=True,exist_ok=True)
target=dest/'EMI_partitioning.pdf'
navy='#102f43';grey='#496375';blue='#1e659d';green='#007b6e';rust='#AC4629'
def word(x,y,s,size=13,c=navy,b=False,right=False):
    pdf.setFillColor(HexColor(c))
    pdf.setFont('Helvetica-Bold' if b else 'Helvetica',size)
    (pdf.drawRightString if right else pdf.drawString)(x,y,s)
def band(x,y,w,h,c):
    pdf.setFillColor(HexColor(c));pdf.rect(x,y,w,h,stroke=0,fill=1)
meas=list(csv.DictReader(open('log_pairs.csv')))
mrun=list(csv.DictReader(open('log_runs.csv')))
plans=meshes+['rmtest']
sums={m:sum(r['mesh']==m for r in meas) for m in plans}
names=['Effects','Communication','Iterations','Interfaces','Halo','Memory']
names+=[m.upper()+'_partition' for m in meshes if sums[m]>1]
names+=[m.upper()+'_combined' for m in meshes if sum(r['mode']=='base' and r['mesh']==m for r in mrun)==3]
def page():
    global stream,pdf
    stream=io.BytesIO();pdf=canvas.Canvas(stream,pagesize=(1008,605))
def finish():
    pdf.save();stream.seek(0)
    return PdfReader(stream).pages[0]
page()
word(34,568,'openCARP     /     EMI PARTITIONING                                         LOCAL STUDY     /     21 DEC 2026',12,blue,True)
word(34,518,'Balancing the extracellular mesh',31,navy,True)
word(34,487,'Peak memory fell in several cases. The MPI ranks exchanged more data.',18,grey)
band(34,452,940,1.3,'#b3cbd6')
for j,(head,num,sub,c) in enumerate([('PEPE   /   P1 peak RSS','-27.1%','234.3 to 170.9 MiB',green),('PEPE   /   P1 traffic','+93.6%','408.2 to 790.3 MiB',rust),('RMTEST   /   halo payload','+15.6%','6,454 to 7,463 KiB per exchange',rust)]):
    x=34+320*j
    word(x,421,head,13,grey,True)
    word(x,380,num,30,c,True)
    word(x,354,sub,13,navy)
band(34,329,940,1.3,'#b3cbd6')
word(34,296,'What changed',15,blue,True)
word(34,272,'Each myocyte stayed on one rank. The balancer moved eligible extracellular tetrahedra in Morton order.',14)
word(34,251,'It kept membrane neighbours fixed. Existing cuts remained, including 6,510 membrane faces on RMTEST.',14)
word(34,215,'What the runs establish',15,blue,True)
word(34,191,f'{len(meas)} matched pairs ran on ten local MPI ranks with PETSc. Each solve covered two 10 µs steps during stimulation.',14)
word(34,170,'One profiled run per case gives preliminary evidence. Compression and swap make the largest RSS estimates uncertain.',14)
word(34,149,'RMTEST completed the P1 tag run. Its balanced solve reached the swap limit. The halo test is a separate measurement.',14)
band(34,24,940,99,'#e7f3f1')
word(51,96,'Recommendation',15,green,True)
word(51,71,'Keep balancing optional. Test a small load tolerance and prefer destination ranks that already share bath faces.',14)
word(51,49,'Compare with PT-SCOTCH on multiple nodes using peak node memory, MPI time and BDDC setup and solve times.',14)
writer=PdfWriter()
writer.add_page(finish());writer.add_outline_item('Findings',0)
for i,name in enumerate(names,1):
    p=PdfReader(out/(name+'.pdf')).pages[0]
    w,h=float(p.mediabox.width),float(p.mediabox.height)
    p.add_transformation((1,0,0,1,0,29))
    p.mediabox.upper_right=(w,h+29);p.cropbox.upper_right=(w,h+29)
    stream=io.BytesIO();pdf=canvas.Canvas(stream,pagesize=(w,h+29))
    band(24,27,w-48,.75,'#cddde4')
    note='Combined effects against !595' if name.endswith('_combined') else 'Matched partitions' if name.endswith('_partition') else 'Partition study'
    word(24,10,'openCARP    /    '+note,10,grey,True)
    word(w-24,10,f'{i+1}   /   {len(names)+1}',10,grey,False,True)
    p.merge_page(finish())
    writer.add_page(p)
    writer.add_outline_item(name.replace('_',' '),i)
writer.add_metadata({'/Title':'EMI partitioning, memory and MPI communication'})
writer.write(target)
book=PdfReader(target);assert len(book.pages)==len(names)+1
for p in book.pages:assert len(p.extract_text())>200
print('Report',len(book.pages),'pages')
