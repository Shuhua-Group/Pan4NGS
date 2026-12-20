#!/usr/bin/env python3
"""Render the branch overview as editable SVG and a high-resolution PNG."""
from pathlib import Path
from html import escape
from PIL import Image, ImageDraw, ImageFont
ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/'docs/images';OUT.mkdir(parents=True,exist_ok=True)
W,H,SCALE=1800,1370,2
im=Image.new('RGB',(W*SCALE,H*SCALE),'white');d=ImageDraw.Draw(im)
svg=[f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}" role="img" aria-labelledby="title desc">',
     '<title id="title">Pan4NGS germline and somatic workflows</title>',
     '<desc id="desc">All routes prepare paired reads, count k-mers and build a personal graph. '
     'PanGenie uses the phased graph panel and paired reads without alignment. '
     'All other callers use projected CHM13v2 alignments. '
     'The two germline columns cover SV, CNV and STR analysis on the left and DeepVariant SNV and indel calling in the middle. '
     'The tumor-only somatic column on the right uses Mutect2 for SNVs and indels or Manta for unscored SV candidates.</desc>',
     '<rect width="100%" height="100%" fill="white"/>']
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
 width=text(x+w/2,y+20,label,21,color)
 assert width<=w-20,label

def panel(x,title,subtitle,color,fill):
 rect(x,400,540,925,fill,fill,radius=20)
 title_width=text(x+270,445,title,30,color,True)
 subtitle_width=text(x+270,480,subtitle,21,MUTED)
 assert title_width<=500 and subtitle_width<=510,title

def group_header(x,width,label,color,rule):
 centre=x+width/2
 half=text(centre,355,label,36,color,True)/2+26
 line([(x,355),(centre-half,355)],rule,3)
 line([(centre+half,355),(x+width,355)],rule,3)

# The shared route ends at HAP. The GBZ and haplotype index are inputs.
rect(40,30,1720,146,'#f5f7fa','#edf1f5',18)
node(60,50,280,106,'Read sources',['Paired FASTQ','or GRCh38 BAM / CRAM'],size=23)
node(380,50,280,106,'Prepare paired reads',['Merge and compress','Split read chunks'],size=23)
node(700,50,280,106,'Count read k-mers',['KMC → KFF','Default k = 29'],size=23)
node(1020,50,340,106,'Build a personal graph',['vg haplotypes','Personalized CPC2 GBZ'],size=24)
node(1400,50,340,106,'CPC2 · CHM13v2',['GBZ + haplotype index'],fill='#fff8e9',stroke='#e6d7ac',size=24)
for a,b in [(340,380),(660,700),(980,1020)]:arrow([(a,103),(b,103)])
arrow([(1400,103),(1360,103)],'#b29a61')

# DECONSTRUCT receives the GBZ directly. Only the other routes require mapping.
line([(1190,156),(1190,195)])
arrow([(1190,195),(310,195),(310,220)],GREEN)
arrow([(1190,195),(1190,220)])
node(40,220,540,88,'Build a phased panel for PanGenie',
     ['vg deconstruct · No read alignment'],GREEN,'#f3f9f6','#c6ded2',25)
node(630,220,1130,88,'Map and project reads for all other callers',
     ['Giraffe → vg surject → CHM13v2 alignments'],INK,'#f5f7fa','#d6e0e8',25)

# Two analysis types, three columns. The input labels identify each route.
group_header(40,1130,'Germline',INK,'#8baab7')
group_header(1220,540,'Somatic',PURPLE,'#baa5d0')
panel(40,'SV / CNV / STR','Panel genotyping and alignment-based analysis',GREEN,'#f3f9f6')
panel(630,'SNV / Indel','DeepVariant calling',BLUE,'#f3f7fc')
panel(1220,'SNV / Indel / SV','Tumor-only SNV/indel calls and SV candidates',PURPLE,'#f8f4fc')

# SV tower: the graph route and the alignment route are visibly separate.
pill(80,520,460,'Phased panel + paired reads',GREEN,'#e1f0e8')
arrow([(310,560),(310,585)],GREEN)
node(80,585,460,95,'PanGenie',['Graph-panel SV / CNV genotypes'],GREEN,stroke='#c6ded2',size=25)
line([(80,710),(540,710)],'#cddfd5',1)
pill(80,740,460,'CHM13v2 alignments',GREEN,'#e1f0e8')
arrow([(310,780),(310,805)],GREEN)
node(80,805,460,100,'Prepare SV evidence BAM',['Retain supplementary / SA evidence','Repair mates · sort · mark duplicates'],GREEN,stroke='#c6ded2',size=24)
# A single short spine shows three parallel callers, never a sequential chain.
line([(310,905),(310,925),(65,925),(65,1215)],GREEN)
for y,title,body in [(955,'Manta','Germline SV discovery'),(1065,'CNVnator','Autosomal read-depth CNV calls'),(1175,'ExpansionHunter','CHM13 catalog-based STR genotypes')]:
 arrow([(65,y+40),(80,y+40)],GREEN)
 node(80,y,460,80,title,[body],GREEN,fill='#e6f2eb',stroke='#c6ded2',size=25)

# Germline small variants use a separate alignment preparation path.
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
node(1510,870,210,100,'Manta',[],PURPLE,stroke='#d9cae8',size=23)
arrow([(1615,970),(1615,1130)],PURPLE)
node(1510,1130,210,110,'SV candidates',['Native tumorSV VCF','Unscored'],PURPLE,fill='#ece3f5',stroke='#cbb5df',size=21)
svg.append('</svg>')
(OUT/'pan4ngs-workflow.svg').write_text('\n'.join(svg)+'\n')
im.save(OUT/'pan4ngs-workflow.png')
print(OUT)
