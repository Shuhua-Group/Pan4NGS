#!/usr/bin/env python3
"""Draw Pan4NGS data flow, separating graph, reads and alignment evidence."""
from pathlib import Path
from html import escape
from PIL import Image, ImageDraw, ImageFont
ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/'docs/images'; OUT.mkdir(parents=True,exist_ok=True)
W,H=1600,1090; SCALE=2
im=Image.new('RGB',(W*SCALE,H*SCALE),'white');d=ImageDraw.Draw(im)
svg=[f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}" role="img" aria-labelledby="title desc">','<title id="title">Pan4NGS data flow</title><desc id="desc">Read k-mers guide CPC2 haplotype sampling to create a personalized GBZ. Giraffe alignments feed DeepVariant calling. Graph-derived panel variants and paired reads feed PanGenie genotyping.</desc>',f'<rect width="{W}" height="{H}" fill="white"/>']
fontdir=Path('/System/Library/Fonts/Supplemental')
fonts={}
def text(x,y,s,size=23,color='#263e50',bold=False,anchor='middle'):
    key=(size,bold)
    if key not in fonts:fonts[key]=ImageFont.truetype(str(fontdir/('Arial Bold.ttf' if bold else 'Arial.ttf')),size*SCALE)
    d.text((x*SCALE,y*SCALE),s,font=fonts[key],fill=color,anchor={'middle':'mm','start':'lm'}[anchor])
    svg.append(f'<text x="{x}" y="{y}" text-anchor="{anchor}" dominant-baseline="central" font-family="Arial, sans-serif" font-size="{size}" font-weight="{700 if bold else 400}" fill="{color}">{escape(s)}</text>')
def box(x,y,w,h,lines,fill='#f2f5f8',stroke='#bccbd5',size=23):
    d.rounded_rectangle((x*2,y*2,(x+w)*2,(y+h)*2),radius=20,fill=fill,outline=stroke,width=2)
    svg.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" rx="10" fill="{fill}" stroke="{stroke}"/>')
    for i,s in enumerate(lines):text(x+w/2,y+h/2+(i-(len(lines)-1)/2)*30,s,size if i==0 else size-2,bold=i==0)
def arrow(points,color='#536d7e'):
    d.line([(int(x*2),int(y*2)) for x,y in points],fill=color,width=4)
    x,y=points[-1];a,b=points[-2]
    if y>b:tri=[(x,y),(x-6,y-10),(x+6,y-10)]
    elif y<b:tri=[(x,y),(x-6,y+10),(x+6,y+10)]
    elif x<a:tri=[(x,y),(x+10,y-6),(x+10,y+6)]
    else:tri=[(x,y),(x-10,y-6),(x-10,y+6)]
    d.polygon([(int(x*2),int(y*2)) for x,y in tri],fill=color)
    svg.append('<polyline points="'+' '.join(f'{x},{y}' for x,y in points)+f'" fill="none" stroke="{color}" stroke-width="2"/>')
    svg.append('<polygon points="'+' '.join(f'{x},{y}' for x,y in tri)+f'" fill="{color}"/>')
# A compact shared preparation row, followed by two balanced analysis lanes.
blue='#356eaa';green='#287f68'
box(40,130,260,110,['Short-read input','Paired FASTQ','or GRCh38 BAM / CRAM'],size=24)
box(340,130,320,110,['Prepare paired reads','Combined FASTQs','Compressed read chunks'],size=24)
box(700,130,300,110,['Count read k-mers','KMC → KFF','Default k = 29'],size=24)
box(1040,130,520,110,['Sample CPC2 haplotypes','vg haplotypes','k-mer-guided diploid sampling'],size=25)
arrow([(300,185),(340,185)])
arrow([(660,185),(700,185)])
arrow([(1000,185),(1040,185)])
box(1040,22,520,72,['CPC2 pangenome · CHM13v2','GBZ + matching haplotype index'],fill='#fff8e9',stroke='#ceb67b',size=24)
arrow([(1300,94),(1300,130)])
box(520,285,560,75,['Sample-specific pangenome graph','Personalized GBZ'],fill='#eef2f6',stroke='#9caebb',size=27)
arrow([(1300,240),(1300,262),(800,262),(800,285)])
# Lane containers organize rather than add steps to the data flow.
box(40,410,740,640,[],fill='#f7f9fd',stroke='#d9e3ee')
box(820,410,740,640,[],fill='#f5faf7',stroke='#d7e8df')
arrow([(800,360),(800,385),(410,385),(410,410)],blue)
arrow([(800,385),(1190,385),(1190,410)],green)
text(410,451,'SNV / Indel calling',29,blue,True)
text(1190,451,'SV / CNV genotyping',29,green,True)
# Explicit read-source text at the consumer replaces long perimeter arrows.
box(80,495,660,110,['Index graph and map read chunks','vg index + vg minimizer → vg giraffe','Read chunks from paired-read preparation'],fill='white',stroke='#c8d7e8',size=25)
box(860,495,660,110,['Deconstruct personalized graph','vg deconstruct → graph VCF'],fill='white',stroke='#c3ded1',size=25)
arrow([(410,605),(410,640)],blue)
arrow([(1190,605),(1190,640)],green)
box(80,640,660,110,['Prepare chromosome alignments','Surject → left-align → ABRA2','Infer sex for chrX / chrY routing'],fill='white',stroke='#c8d7e8',size=25)
box(860,640,660,110,['Prepare graph-derived variant panel','Filter graph VCF → PanGenie input'],fill='white',stroke='#c3ded1',size=25)
arrow([(410,750),(410,785)],blue)
arrow([(1190,750),(1190,785)],green)
box(80,785,660,110,['Call SNVs and indels','DeepVariant','Post-process → concatenate'],fill='white',stroke='#c8d7e8',size=25)
box(860,785,660,110,['Genotype graph-represented variants','PanGenie-index → PanGenie','Combined paired reads from read preparation'],fill='white',stroke='#c3ded1',size=25)
arrow([(410,895),(410,930)],blue)
arrow([(1190,895),(1190,930)],green)
box(80,930,660,85,['SNV / Indel calls','<sample>.WGS.final.vcf.gz + .tbi'],fill='#e1edfc',stroke='#9db7d7',size=25)
box(860,930,660,85,['Graph-panel genotypes','<sample>_genotyping.vcf'],fill='#e0f0e7',stroke='#9abfac',size=25)
svg.append('</svg>')
(OUT/'pan4ngs-workflow.svg').write_text('\n'.join(svg)+'\n');im.save(OUT/'pan4ngs-workflow.png')
print(OUT)
