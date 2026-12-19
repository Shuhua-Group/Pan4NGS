#!/usr/bin/env python3
"""Render the branch overview as editable SVG and a high-resolution PNG."""
from pathlib import Path
from html import escape
from PIL import Image, ImageDraw, ImageFont
ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/'docs/images';OUT.mkdir(parents=True,exist_ok=True)
W,H,SCALE=1800,1370,2
im=Image.new('RGB',(W*SCALE,H*SCALE),'white');d=ImageDraw.Draw(im)
svg=[f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}" role="img" aria-labelledby="title desc">', '<title id="title">Pan4NGS workflow</title><desc id="desc">Shared sample-specific CPC2 graph construction and graph alignment, followed by SV/CNV/STR, germline SNV/Indel, or tumor-only somatic analysis. PanGenie takes personal GBZ and paired reads directly. SV-aware alignments preserve supplementary evidence. Somatic SNV preparation uses left alignment and GATK duplicate marking before Mutect2.</desc>','<rect width="100%" height="100%" fill="white"/>']
fonts={};fontdir=Path('/System/Library/Fonts/Supplemental')
INK='#253b4d';MUTED='#526779';BLUE='#356eaa';GREEN='#287f68';PURPLE='#7953a1'
def text(x,y,s,size=23,color=INK,bold=False,anchor='middle'):
 key=(size,bold)
 if key not in fonts:fonts[key]=ImageFont.truetype(str(fontdir/('Arial Bold.ttf' if bold else 'Arial.ttf')),size*SCALE)
 d.text((x*SCALE,y*SCALE),s,font=fonts[key],fill=color,anchor={'middle':'mm','start':'lm'}[anchor])
 svg.append(f'<text x="{x}" y="{y}" text-anchor="{anchor}" dominant-baseline="central" font-family="Arial, sans-serif" font-size="{size}" font-weight="{700 if bold else 400}" fill="{color}">{escape(s)}</text>')
 return d.textlength(s,font=fonts[key])/SCALE

def rect(x,y,w,h,fill='white',stroke='#d6e0e8',radius=13):
 d.rounded_rectangle((x*SCALE,y*SCALE,(x+w)*SCALE,(y+h)*SCALE),radius=radius*SCALE,fill=fill,outline=stroke,width=2)
 svg.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" rx="{radius}" fill="{fill}" stroke="{stroke}"/>')

def node(x,y,w,h,title,lines=(),color=INK,fill='white',stroke='#d6e0e8',size=24):
 rect(x,y,w,h,fill,stroke)
 entries=[title,*lines];gap=30
 for i,s in enumerate(entries):
  width=text(x+w/2,y+h/2+(i-(len(entries)-1)/2)*gap,s,size if i==0 else size-2,color if i==0 else MUTED,i==0)
  assert width<=w-24,f'Text exceeds box: {s}'
 assert len(entries)*gap<=h+8,title

def line(points,color='#8294a3',width=2):
 d.line([(int(x*SCALE),int(y*SCALE)) for x,y in points],fill=color,width=width*SCALE)
 svg.append('<polyline points="'+' '.join(f'{x},{y}' for x,y in points)+f'" fill="none" stroke="{color}" stroke-width="{width}" stroke-linejoin="round"/>')

def arrow(points,color='#8294a3'):
 line(points,color);x,y=points[-1];a,b=points[-2]
 if y>b:tri=[(x,y),(x-5,y-9),(x+5,y-9)]
 elif y<b:tri=[(x,y),(x-5,y+9),(x+5,y+9)]
 elif x<a:tri=[(x,y),(x+9,y-5),(x+9,y+5)]
 else:tri=[(x,y),(x-9,y-5),(x-9,y+5)]
 d.polygon([(int(x*SCALE),int(y*SCALE)) for x,y in tri],fill=color)
 svg.append('<polygon points="'+' '.join(f'{x},{y}' for x,y in tri)+f'" fill="{color}"/>')

def pill(x,y,w,label,color,fill):
 rect(x,y,w,40,fill,fill,radius=20)
 assert text(x+w/2,y+20,label,21,color)<=w-20,label

def panel(x,title,subtitle,color,fill):
 rect(x,410,540,915,fill,fill,radius=20)
 text(x+270,451,title,30,color,True)
 text(x+270,485,subtitle,21,MUTED)

# Common preparation stays horizontal; reference resources enter graph sampling.
rect(40,130,1720,205,'#f5f7fa','#edf1f5',18)
node(60,160,280,105,'Read sources',['Paired FASTQ','or GRCh38 BAM / CRAM'],size=23)
node(380,160,280,105,'Prepare paired reads',['Merge and compress','Split read chunks'],size=23)
node(700,160,280,105,'Count read k-mers',['KMC → KFF','Default k = 29'],size=23)
node(1020,160,340,105,'Build personal graph',['vg haplotypes','Personalized CPC2 GBZ'],size=24)
node(1400,160,340,105,'Map and project reads',['Giraffe → surject','CHM13v2 alignments'],size=24)
for a,b in [(340,380),(660,700),(980,1020),(1360,1400)]:arrow([(a,212),(b,212)])
node(1020,30,340,85,'CPC2 · CHM13v2',['GBZ + haplotype index'],fill='#fff8e9',stroke='#e6d7ac',size=24)
arrow([(1190,115),(1190,160)],'#b29a61')
text(900,302,'Shared outputs: personal GBZ · paired reads · projected alignments',23,MUTED)
# The bus distributes the preparation outputs, not a single identical BAM.
line([(900,335),(900,365),(310,365)]);line([(900,365),(1490,365)])
for x,c in [(310,GREEN),(900,BLUE),(1490,PURPLE)]:arrow([(x,365),(x,410)],c)
panel(40,'SV / CNV / STR','Graph genotyping + alignment-based discovery',GREEN,'#f3f9f6')
panel(630,'Germline SNV / Indel','DeepVariant calling',BLUE,'#f3f7fc')
panel(1220,'Somatic · tumor-only','SNV / Indel calling + SV candidates',PURPLE,'#f8f4fc')

# SV tower: the graph route and the alignment route are visibly separate.
pill(80,520,460,'Personal GBZ + paired reads',GREEN,'#e1f0e8')
arrow([(310,560),(310,585)],GREEN)
node(80,585,460,95,'PanGenie',['Graph-panel SV / CNV genotypes'],GREEN,stroke='#c6ded2',size=25)
line([(80,710),(540,710)],'#cddfd5',1)
pill(80,740,460,'CHM13v2 alignments',GREEN,'#e1f0e8')
arrow([(310,780),(310,805)],GREEN)
node(80,805,460,100,'Prepare SV evidence BAM',['Retain supplementary / SA evidence','Repair mates · sort · mark duplicates'],GREEN,stroke='#c6ded2',size=24)
# A single short spine shows three parallel callers, never a sequential chain.
line([(310,905),(310,925),(65,925),(65,1230)],GREEN)
for y,title,body in [(955,'Manta','Germline SV discovery'),(1065,'CNVnator','Autosomal read-depth CNV calls'),(1175,'ExpansionHunter','CHM13 catalog-based STR genotypes')]:
 arrow([(65,y+40),(80,y+40)],GREEN)
 node(80,y,460,80,title,[body],GREEN,fill='#e6f2eb',stroke='#c6ded2',size=25)

# Germline tower: one direct vertical sequence.
pill(670,520,460,'CHM13v2 alignments',BLUE,'#e3ecf8')
for y,title,body in [(585,'Prepare chromosome alignments','Sex routing · split · left-align'),(755,'ABRA2','Indel realignment'),(925,'DeepVariant','Call SNVs and indels')]:
 node(670,y,460,100,title,[body],BLUE,stroke='#cad9ed',size=25)
arrow([(900,560),(900,585)],BLUE)
for y in [685,855,1025]:arrow([(900,y),(900,y+70)],BLUE)
node(670,1095,460,110,'SNV / Indel callset',['Concatenate chromosome VCFs','CHM13v2 coordinates'],BLUE,fill='#e3ecf8',stroke='#c0d2e9',size=25)

# Somatic tower: parallel small-variant and SV paths, without perimeter bypasses.
pill(1260,520,460,'CHM13v2 alignments',PURPLE,'#ece3f5')
line([(1490,560),(1490,570),(1365,570)],PURPLE);line([(1490,570),(1615,570)],PURPLE)
arrow([(1365,605),(1365,620)],PURPLE);arrow([(1615,605),(1615,620)],PURPLE)
text(1365,590,'SNV / Indel',20,PURPLE,True);text(1615,590,'SV',20,PURPLE,True)
node(1260,620,210,110,'Left-align',['By chromosome'],PURPLE,stroke='#d9cae8',size=23)
node(1260,790,210,110,'Mark duplicates',['GATK','MarkDuplicates'],PURPLE,stroke='#d9cae8',size=22)
node(1260,960,210,110,'Mutect2',['Orientation model'],PURPLE,stroke='#d9cae8',size=23)
node(1260,1130,210,110,'Filter + combine',['SNV / Indel VCFs'],PURPLE,fill='#ece3f5',stroke='#cbb5df',size=22)
for y in [730,900,1070]:arrow([(1365,y),(1365,y+60)],PURPLE)
node(1510,620,210,140,'SV evidence BAM',['Supplementary / SA','Mate repair · sort','Mark duplicates'],PURPLE,stroke='#d9cae8',size=21)
arrow([(1615,760),(1615,870)],PURPLE)
node(1510,870,210,100,'Manta',['Tumor-only mode'],PURPLE,stroke='#d9cae8',size=23)
arrow([(1615,970),(1615,1130)],PURPLE)
node(1510,1130,210,110,'SV candidates',['Native tumorSV VCF','Unscored'],PURPLE,fill='#ece3f5',stroke='#cbb5df',size=21)
svg.append('</svg>')
(OUT/'pan4ngs-workflow.svg').write_text('\n'.join(svg)+'\n')
im.save(OUT/'pan4ngs-workflow.png')
print(OUT)
