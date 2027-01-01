# Draws the README diagram with made-up counts. Run from the repository root:
#   python3 data-raw/graphical-abstract.py
# It writes data-raw/graphical-abstract.svg. Render that at twice its size, with
# the font Source Sans 3 installed, to man/figures/graphical-abstract.png.
import random
random.seed(6)
INK,MUT,LINE='#1b2430','#5b6673','#8a95a1'
COL={'Batch 1':'#D55E00','Reference':'#0072B2','Batch 2':'#009E73'}
def mix(c,t):  # t from 0 (nearly white) to 1 (full colour)
    r=[int(c[i:i+2],16) for i in(1,3,5)]; t=.10+.90*max(0,min(1,t)); return '#%02x%02x%02x'%tuple(round(255+(v-255)*t) for v in r)
# made-up log expression: genes x (2 control, 2 treated), one batch effect per gene and batch
G=7; base=[.45,.62,.35,.55,.42,.6,.5]; grp=[.36,-.34,0,.32,0,-.36,0]
eff={'Batch 1':[.34,-.3,.4,-.28,.36,.28,-.34],'Reference':[0]*G,'Batch 2':[-.3,.26,.36,.3,-.3,-.28,.34]}
noise={b:[[random.uniform(-.045,.045) for _ in range(4)] for _ in range(G)] for b in COL}
for b in COL:          # noise around each group average
    for r in noise[b]:
        for k in(0,2): m=(r[k]+r[k+1])/2; r[k]-=m; r[k+1]-=m
def val(b,g,s,adj):
    w=1.7 if adj and b!='Reference' else 1
    return base[g]+grp[g]*(.5 if s>1 else -.5)+(0 if adj else eff[b][g])+noise[b][g][s]*w
C=30; GAP=16; BW=4*C; TW=3*BW+2*GAP; TH=G*C; Y=118; W=1640; o=[]
T=lambda x,y,s,z=22,c=INK,w=400,a='middle':o.append(f'<text x="{x}" y="{y}" font-size="{z}" fill="{c}" font-weight="{w}" text-anchor="{a}">{s}</text>')
def table(x,adj,title):
    T(x+TW/2,40,title,30,INK,700)
    for i,b in enumerate(COL):
        bx=x+i*(BW+GAP); T(bx+BW/2,Y-22,b,20,COL[b],600)
        o.append(f'<rect x="{bx}" y="{Y-12}" width="{BW}" height="5" rx="2.5" fill="{COL[b]}"/>')
        for g in range(G):
            for s in range(4):
                o.append(f'<rect x="{bx+s*C+1}" y="{Y+g*C+1}" width="{C-2}" height="{C-2}" rx="3" fill="{mix(COL["Reference"] if adj else COL[b],val(b,g,s,adj))}"/>')
L=62; R=W-40-TW; table(L,False,'Raw counts'); table(R,True,'Adjusted counts')
mid=Y+TH/2
def arrow(p): o.append(f'<path d="{p}" fill="none" stroke="{LINE}" stroke-width="3" marker-end="url(#a)"/>')
bw,bh,g=184,128,34; x0=(L+TW+R)/2+2-(3*bw+2*g)/2
steps=[('Fit','one model to','all batches'),('Shift','each batch to','the reference'),('Widen','by the uncertainty','of each shift')]
arrow(f'M{L+TW+12} {mid}H{x0-10}')
for i,(h,a,b) in enumerate(steps):
    x=x0+i*(bw+g); o.append(f'<rect x="{x}" y="{mid-bh/2}" width="{bw}" height="{bh}" rx="12" fill="#f3f6f9" stroke="{INK}" stroke-width="2"/>')
    T(x+bw/2,mid-22,h,28,INK,700); T(x+bw/2,mid+13,a,20,MUT); T(x+bw/2,mid+38,b,20,MUT)
    arrow(f'M{x+bw+4} {mid}H{x+bw+g-10}' if i<2 else f'M{x+bw+4} {mid}H{R-22}')
# the reference goes round the method
a=L+BW+GAP+BW/2; b=R+BW+GAP+BW/2; yb=Y+TH+58; rb=COL['Reference']
o.append(f'<path d="M{a} {Y+TH+10}V{yb-14}q0 14 14 14H{b-14}q14 0 14 -14V{Y+TH+22}" fill="none" stroke="{rb}" stroke-width="3" marker-end="url(#b)"/>')
o.append(f'<rect x="{W/2-180}" y="{yb-16}" width="360" height="32" fill="#fff"/>'); T(W/2,yb+7,'Reference counts stay the same',22,rb,600)
o.append(f'<text transform="translate({L-16} {mid}) rotate(-90)" font-size="20" fill="{MUT}" text-anchor="middle">Genes</text>')
kx=W/2-78; T(kx-12,Y-22,'Few counts',20,MUT,400,'end'); T(kx+168,Y-22,'Many',20,MUT,400,'start')
for i in range(6): o.append(f'<rect x="{kx+i*26}" y="{Y-38}" width="22" height="20" rx="3" fill="{mix(INK,i/5*.8)}"/>')
H=yb+34
mk=lambda i,c:f'<marker id="{i}" viewBox="0 0 10 10" refX="6" refY="5" markerWidth="5" markerHeight="5" orient="auto"><path d="M0 0L10 5L0 10z" fill="{c}"/></marker>'
open('data-raw/graphical-abstract.svg','w').write(f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} {H}" width="{W}" height="{H}"><defs><style>text{{font-family:"Source Sans 3",sans-serif}}</style>{mk("a",LINE)}{mk("b",rb)}</defs><rect width="{W}" height="{H}" fill="#fff"/>{"".join(o)}</svg>'); print(W,H)
