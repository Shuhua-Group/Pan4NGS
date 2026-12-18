#!/usr/bin/env python3
"""Draw Pan4NGS data flow, separating graph, reads and alignment evidence."""
from pathlib import Path
from html import escape
from PIL import Image, ImageDraw, ImageFont
ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/'docs/images'; OUT.mkdir(parents=True,exist_ok=True)
W,H=1800,1630; SCALE=2
im=Image.new('RGB',(W*SCALE,H*SCALE),'white');d=ImageDraw.Draw(im)
svg=[f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}" role="img" aria-labelledby="title desc">','<title id="title">Pan4NGS data flow</title><desc id="desc">Germline analysis supports DeepVariant, PanGenie and separate Manta, CNVnator and ExpansionHunter branches. All branches use sample-derived personal CPC2 graphs and Giraffe mappings. Germline and somatic SNV paths share surjection, with somatic left alignment and GATK duplicate marking before per-chromosome Mutect2. SV projection preserves supplementary evidence. All coordinates are CHM13v2.</desc>',f'<rect width="{W}" height="{H}" fill="white"/>']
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
# Shared source-aligned graph/mapping preparation, with SV / germline / somatic towers.
blue='#356eaa';green='#287f68';purple='#7953a1'
box(40,130,300,110,['Short-read input','Paired FASTQ','or GRCh38 BAM / CRAM'],size=25)
box(380,130,340,110,['Prepare paired reads','Combined FASTQs','Compressed read chunks'],size=25)
box(760,130,320,110,['Count read k-mers','KMC → KFF','Default k = 29'],size=24)
box(1120,130,640,110,['Sample CPC2 haplotypes','vg haplotypes','k-mer-guided diploid sampling'],size=25)
for a,b in [(340,380),(720,760),(1080,1120)]:arrow([(a,185),(b,185)])
box(1120,22,640,72,['CPC2 pangenome · CHM13v2','GBZ + matching haplotype index'],fill='#fff8e9',stroke='#ceb67b',size=25)
arrow([(1440,94),(1440,130)])
box(620,285,560,75,['Sample-specific pangenome graph','Personalized GBZ'],fill='#eef2f6',stroke='#9caebb',size=27)
arrow([(1440,240),(1440,262),(900,262),(900,285)])
arrow([(900,360),(900,395)])
box(620,395,560,85,['Index personal graph and map reads','vg index + vg minimizer → Giraffe'],size=25)
arrow([(900,480),(900,510)])
box(620,510,560,85,['Project graph alignments','vg surject → CHM13v2 BAM'],size=25)
for x,fill,stroke in [(40,'#f5faf7','#d7e8df'),(630,'#f7f9fd','#d9e3ee'),(1220,'#faf7fc','#e1d7ed')]:box(x,650,540,930,[],fill=fill,stroke=stroke)
arrow([(900,595),(900,620)])
for x,col in [(60,green),(900,blue),(1240,purple)]:arrow([(900,620),(x,620),(x,650)],col)
text(310,691,'SV / CNV / STR',29,green,True)
text(900,691,'Germline SNV / Indel',29,blue,True)
text(1490,691,'Somatic · tumor-only',29,purple,True)
# PanGenie branches from the graph itself; discovery branches use read alignments.
arrow([(620,322),(20,322),(20,820),(80,820)],green)
box(80,735,460,170,['Graph-panel genotyping','Deconstruct graph → variant panel','PanGenie-index → PanGenie','Combined paired reads','Graph-represented SV / CNV genotypes'],fill='white',stroke='#c3ded1',size=24)
arrow([(60,650),(60,1030),(80,1030)],green)
box(80,980,460,100,['Prepare SV evidence BAM','Keep supplementary / SA evidence','Mate repair → sort → mark duplicates'],fill='white',stroke='#c3ded1',size=24)
for y,lines in [(1140,['Manta · SV discovery','Native germline SV VCF']),
 (1260,['CNVnator · autosomal CNVs','Read depth + GC correction']),
 (1380,['ExpansionHunter · STR','CHM13 catalog-based repeat genotyping'])]:
 box(80,y,460,90,lines,fill='#e0f0e7',stroke='#9abfac',size=24)
 arrow([(310,1080),(310,1110),(60,1110),(60,y+45),(80,y+45)],green)
# Existing germline small-variant preparation and caller.
arrow([(900,710),(900,735)],blue)
for y,lines in [(735,['Prepare chromosome alignments','Sex routing → per-chr left-align']),
 (945,['Realign indels','ABRA2']),
 (1155,['Call SNVs and indels','DeepVariant','Post-process → concatenate']),
 (1365,['SNV / Indel calls','<sample>.WGS.final.vcf.gz + .tbi'])]:
 box(670,y,460,120,lines,fill='white' if y<1365 else '#e1edfc',stroke='#c8d7e8',size=24)
 if y<1365:arrow([(900,y+120),(900,y+210)],blue)
# Mutect2 follows source steps 160 -> 161 -> 190; SV callers bypass left-align/ABRA2.
arrow([(1240,650),(1240,780),(1260,780)],purple)
box(1260,735,460,90,['160 · Per-chromosome preparation','Split projected BAM → left-align'],fill='white',stroke='#d8cce5',size=24)
arrow([(1490,825),(1490,890)],purple)
box(1260,890,460,90,['161 · Mark duplicates','GATK MarkDuplicates · retain reads'],fill='white',stroke='#d8cce5',size=24)
arrow([(1490,980),(1490,1045)],purple)
box(1260,1045,460,175,['190 · Tumor-only Mutect2','Per chromosome → orientation model','Optional contamination → filtering','Concatenate chromosome callsets','Native filtered + selected final VCFs'],fill='#eee5f6',stroke='#bca3d2',size=24)
arrow([(1240,780),(1240,1410),(1260,1410)],purple)
box(1260,1345,460,130,['Manta · tumor-only SV candidates','SV evidence BAM; no left-align / ABRA2','Native unscored tumorSV VCF'],fill='#eee5f6',stroke='#bca3d2',size=24)
svg.append('</svg>')
(OUT/'pan4ngs-workflow.svg').write_text('\n'.join(svg)+'\n');im.save(OUT/'pan4ngs-workflow.png')
print(OUT)
