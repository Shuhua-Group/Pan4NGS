#!/usr/bin/env python3
"""Draw Pan4NGS data flow, separating graph, reads and alignment evidence."""
from pathlib import Path
from html import escape
from PIL import Image, ImageDraw, ImageFont
ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/'docs/images'; OUT.mkdir(parents=True,exist_ok=True)
W,H=1800,1360; SCALE=2
im=Image.new('RGB',(W*SCALE,H*SCALE),'white');d=ImageDraw.Draw(im)
svg=[f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}" role="img" aria-labelledby="title desc">','<title id="title">Pan4NGS data flow</title><desc id="desc">Germline analysis supports DeepVariant, PanGenie and separate Manta, CNVnator and ExpansionHunter branches. Tumor-only somatic analysis maps reads to the full CPC2 graph, followed by Mutect2 or Manta candidate discovery. All coordinates are CHM13v2.</desc>',f'<rect width="{W}" height="{H}" fill="white"/>']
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
    for i,s in enumerate(lines):
        point_size=size if i==0 else size-2
        text(x+w/2,y+h/2+(i-(len(lines)-1)/2)*30,s,point_size,bold=i==0)
        assert d.textlength(s,font=fonts[(point_size,i==0)])/SCALE <= w-24, f'Text exceeds box: {s}'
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
# Extend the approved k-mer / personal-GBZ layout into three analysis towers.
blue='#356eaa';green='#287f68';purple='#7953a1'
box(40,130,300,110,['Short-read input','Paired FASTQ','or GRCh38 BAM / CRAM'],size=25)
box(380,130,340,110,['Prepare paired reads','Combined FASTQs','Compressed read chunks'],size=25)
box(760,130,320,110,['Count read k-mers','Germline reads','KMC → KFF · default k = 29'],size=24)
box(1120,130,640,110,['Sample CPC2 haplotypes','vg haplotypes','k-mer-guided diploid sampling'],size=25)
for a,b in [(340,380),(720,760),(1080,1120)]:arrow([(a,185),(b,185)])
box(1120,22,640,72,['CPC2 pangenome · CHM13v2','GBZ + matching haplotype index'],fill='#fff8e9',stroke='#ceb67b',size=25)
arrow([(1440,94),(1440,130)])
box(620,285,560,75,['Sample-specific pangenome graph','Personalized GBZ'],fill='#eef2f6',stroke='#9caebb',size=27)
arrow([(1440,240),(1440,262),(900,262),(900,285)])
for x,fill,stroke in [(40,'#f7f9fd','#d9e3ee'),(630,'#f5faf7','#d7e8df'),(1220,'#faf7fc','#e1d7ed')]:box(x,410,540,910,[],fill=fill,stroke=stroke)
arrow([(900,360),(900,385)])
for x,col in [(310,blue),(650,green)]:arrow([(900,385),(x,385),(x,410)],col)
text(310,451,'SNV / Indel calling',29,blue,True)
text(900,451,'SV / CNV / STR',29,green,True)
text(1490,451,'Somatic calling',29,purple,True)
# Preserve the four established small-variant steps.
for y,lines in [(495,['Index graph and map read chunks','vg index + vg minimizer → Giraffe','Read chunks from read preparation']),
 (700,['Prepare chromosome alignments','Surject → left-align → ABRA2','Infer sex for chrX / chrY routing']),
 (905,['Call SNVs and indels','DeepVariant','Post-process → concatenate']),
 (1110,['SNV / Indel calls','<sample>.WGS.final.vcf.gz + .tbi'])]:
 box(80,y,460,120,lines,fill='white' if y<1110 else '#e1edfc',stroke='#c8d7e8',size=24)
 if y<1110:arrow([(310,y+120),(310,y+205)],blue)
# Independent graph-panel and alignment-discovery paths within the green tower.
box(670,495,460,180,['Graph-panel genotyping','Deconstruct graph → variant panel','PanGenie-index → PanGenie','Combined paired reads','Graph-represented SV / CNV genotypes'],fill='white',stroke='#c3ded1',size=24)
box(670,745,460,110,['Prepare discovery evidence BAM','Index + Giraffe → surject','Keep supplementary; mark duplicates'],fill='white',stroke='#c3ded1',size=24)
arrow([(650,410),(650,550),(670,550)],green)
arrow([(650,550),(650,800),(670,800)],green)
for y,lines in [(920,['Manta · SV discovery','Native germline SV VCF']),
 (1040,['CNVnator · autosomal CNVs','Read depth + GC correction']),
 (1160,['ExpansionHunter · STR','CHM13 catalog-based repeat genotyping'])]:
 box(670,y,460,90,lines,fill='#e0f0e7',stroke='#9abfac',size=24)
 arrow([(900,855),(900,885),(650,885),(650,y+45),(670,y+45)],green)
# Full CPC2 bypass for tumor-only; matched cases use the normal's personal graph.
arrow([(1760,58),(1785,58),(1785,565),(1720,565)],purple)
box(1260,495,460,140,['Tumor-only graph','Full CHM13v2 CPC2 GBZ','Paired reads from read preparation','No tumor diploid sampling'],fill='white',stroke='#d8cce5',size=23)
arrow([(1490,470),(1490,495)],purple)
arrow([(1490,635),(1490,705)],purple)
box(1260,705,460,120,['Prepare somatic evidence BAM','Index + Giraffe → surject','Supplementary / SA; mark duplicates'],fill='white',stroke='#d8cce5',size=24)
arrow([(1490,825),(1490,900),(1370,900),(1370,975)],purple)
arrow([(1490,900),(1610,900),(1610,975)],purple)
box(1260,975,220,255,['Mutect2','SNV / Indel calling','Orientation priors','Optional estimates','FilterMutectCalls','Native VCF'],fill='#eee5f6',stroke='#bca3d2',size=23)
box(1500,975,220,255,['Manta','SV discovery','Tumor-only','unscored candidates','Native tumorSV VCF'],fill='#eee5f6',stroke='#bca3d2',size=23)
svg.append('</svg>')
(OUT/'pan4ngs-workflow.svg').write_text('\n'.join(svg)+'\n');im.save(OUT/'pan4ngs-workflow.png')
print(OUT)
