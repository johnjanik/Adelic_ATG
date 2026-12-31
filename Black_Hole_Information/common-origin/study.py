from pathlib import Path
from math import log10
import csv, tempfile
scratch=tempfile.TemporaryDirectory(prefix='atg-origin-')
tmp=Path(scratch.name)
import io, os
os.environ['MPLCONFIGDIR']=str(tmp/'mpl')
os.environ['XDG_CACHE_HOME']=str(tmp/'cache')
import matplotlib
matplotlib.use('Agg')
matplotlib.rcParams.update({'pdf.fonttype':42,'mathtext.fontset':'stix','font.family':'DejaVu Serif'})
from matplotlib.mathtext import math_to_image
from matplotlib.font_manager import FontProperties
from reportlab.pdfgen import canvas
from reportlab.lib.colors import HexColor
from reportlab.lib.pagesizes import A4
from reportlab.lib.styles import ParagraphStyle
from reportlab.platypus import Paragraph
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfbase import pdfmetrics
import fitz

base=Path('/usr/share/fonts/truetype')
for k,v in [('Ser','liberation/LiberationSerif-Regular'),('SerB','liberation/LiberationSerif-Bold'),('SerI','liberation/LiberationSerif-Italic'),('Sans','dejavu/DejaVuSans'),('SB','dejavu/DejaVuSans-Bold'),('Math','dejavu/DejaVuSerif'),('Mono','dejavu/DejaVuSansMono')]:
    pdfmetrics.registerFont(TTFont(k,str(base/(v+'.ttf'))))
pdfmetrics.registerFontFamily('Ser',normal='Ser',bold='SerB',italic='SerI',boldItalic='SerB')
pdfmetrics.registerFontFamily('Sans',normal='Sans',bold='SB',italic='Sans',boldItalic='SB')
W,H=A4
c=canvas.Canvas(str(tmp/'body.pdf'),pagesize=A4,invariant=1)
c.setTitle("Can one exchange set a common origin?")
c.setAuthor("Adelic ATG · black hole information")
c.setSubject('Arithmetic matter, transverse modular inclusions and the Bekenstein comparison')
M=48; R=W-M; U=R-M
ink='#142D42'; teal='#096B63'; orange='#97411F'; grey='#435E70';line='#C9DAD9';pale='#EDF6F4';faint='#F5F7F9';light='#F9EFE8'
formulas=[]
revision='09765919879afcd38c6d503c9d94b3f96cb1a3fd'
url='https://github.com/johnjanik/Adelic_ATG/blob/'+revision+'/'
def note_link(name,page_num):
    if name in ('emergence','bekenstein','growth','modular','marking'):
        path='atg/'+name+'/atg-'+name
    else:
        path='Black_Hole_Information/'+name+'/'+name
    return url+path+'.pdf#page='+str(page_num)

def text(x,y,s,font='Sans',size=9,col=ink,align='left'):
    w=pdfmetrics.stringWidth(s,font,size)
    ll=x if align=='left' else x-w if align=='right' else x-w/2
    if ll<M-2 or ll+w>R+2:raise ValueError((ll,w,s))
    c.setFillColor(HexColor(col));c.setFont(font,size)
    c.drawString(ll,H-y,s)
    return w
def bar(x,t,w,h,color):
    c.setFillColor(HexColor(color));c.rect(x,H-t-h,w,h,fill=1,stroke=0)
def segment(x,y,x2,y2,col=line,lw=0.7):
    c.setLineWidth(lw);c.setStrokeColor(HexColor(col));c.line(x,H-y,x2,H-y2)
def paragraph(s,x,t,width,font='Ser',size=12.6,leading=16.7,col=ink):
    q=Paragraph(s,ParagraphStyle('s',fontName=font,fontSize=size,leading=leading,textColor=HexColor(col),spaceAfter=0))
    _,h=q.wrap(width,1000);q.drawOn(c,x,H-t-h);return h
def p(s,dy=9,size=12.6,lead=16.7):
    global y
    y+=paragraph(s,M,y,U,size=size,leading=lead)+dy
def heading(s):
    global y
    y+=16;text(M,y,s,'SB',12,teal);y+=7
def begin(i,section,title,sub):
    global y,page
    page=i
    c.bookmarkPage('p'+str(i));c.addOutlineEntry(title,'p'+str(i),level=0)
    text(M,36,'ADELIC  ATG     /     BLACK HOLE INFORMATION','SB',8.1,teal)
    text(R,36,'COMMON ORIGIN   /   %02d  OF  16'%i,'SB',8.1,grey,'right')
    segment(M,48,R,48,ink,1.15)
    text(M,72,section.upper(),'SB',8.4,orange)
    text(M,104,title,'SerB',26.8)
    h=paragraph(sub,M,116,U,'Sans',10.2,14.2,grey)
    y=116+h+16
def equation(s,size=15,dy=9,top=2):
    global y
    bio=io.BytesIO()
    math_to_image('$'+s+'$',bio,prop=FontProperties(size=size),dpi=72,format='pdf',color=ink)
    pdf=bio.getvalue()
    with fitz.open(stream=pdf,filetype='pdf') as f: w,h=f[0].rect.width,f[0].rect.height
    scale=min(1,(U-9)/w)
    if scale<.95:print('eqscale',round(scale,2))
    w*=scale;h*=scale;y+=top
    formulas.append((page-1,fitz.Rect((W-w)/2,y,(W+w)/2,y+h),pdf));y+=h+dy
def note(tag,s,neg=False):
    global y
    shade=light if neg else pale
    col=orange if neg else teal
    style=ParagraphStyle('s',fontName='Ser',fontSize=12.5,leading=16.4,textColor=HexColor(ink))
    q=Paragraph(s,style)
    _,h=q.wrap(U-31,1000)
    bar(M,y,U,h+36,shade);bar(M,y,2.5,h+36,col)
    text(M+14,y+15,tag.upper(),'SB',8.3,col)
    q.drawOn(c,M+14,H-y-h-24);y+=h+46
def table(rows,widths,right=None,row=22):
    global y
    if right is None:right=list(range(1,len(widths)))
    pos=[M+sum(widths[:i]) for i in range(len(widths))]
    for j,r in enumerate(rows):
        bar(M,y,U,row,ink if not j else faint if j%2 else '#FFFFFF')
        for i,a in enumerate(r):
            w=text(pos[i]+(widths[i]-9 if i in right else 9),y+row/2+3.2,a,'SB' if not j else 'Sans',8.4 if j==0 else 9.45,'#FFFFFF' if j==0 else ink,'right' if i in right else 'left')
            if w>widths[i]-14:print('Column warning',w,widths[i],a)
        y+=row
    segment(M,y,R,y);y+=10
def end(links):
    print('Page',page,'bottom',round(y,1))
    if y>759: print('overflow',page,round(y-759))
    segment(M,770,R,770)
    x=M
    for label,target in links:
        ww=text(x,787,label,'Sans',8.25,teal)
        segment(x,789,x+ww,789,teal,.4)
        c.linkURL(target,(x,H-792,x+ww,H-777),relative=0)
        x+=ww+14
    text(M,807,'Adelic ATG   /   Can one exchange set a common origin?','Sans',8.1,grey)
    text(R,807,'Baseline   '+revision[:7],'Mono',8.1,grey,'right')
    c.linkURL('https://github.com/johnjanik/Adelic_ATG/tree/'+revision,(R-104,H-812,R,H-797),relative=0)
    c.showPage()
bek='https://doi.org/10.1103/PhysRevD.23.287'
casini='https://arxiv.org/abs/0804.2182'
longoxu='https://arxiv.org/abs/1802.07184'
mtw='https://arxiv.org/abs/2107.00039'

bw='https://doi.org/10.1063/1.522605'
lw='https://arxiv.org/abs/1004.0616'
em=lambda pg:note_link('emergence',pg)
mod=lambda pg:note_link('modular-response',pg)
prev=lambda pg:note_link('null-bound',pg)
def mirror(pos):
    c.setStrokeColor(HexColor(ink))
    c.setLineWidth(.8)
    c.setFillColor(HexColor(pale))
    shape=c.beginPath()
    for j,(a,b) in enumerate(pos):
        (shape.moveTo if j==0 else shape.lineTo)(a,H-b)
    shape.close()
    c.drawPath(shape,stroke=1,fill=1)

pair=lambda pg:note_link('paired-cuts',pg)
contact=lambda pg:note_link('continuous',pg)
detect=lambda pg:note_link('detectors',pg)
mix=lambda pg:note_link('dirac-mixing',pg)
def read_table(filename):
    with open(filename+'.csv',encoding='utf8') as fd:
        return list(csv.DictReader(fd))

begin(1,'Result    /    Arithmetic matter and the Bekenstein bound','Can one exchange set a common origin?',
      'A local transition would place the records it joins at the same point. Two exact arithmetic signs separate active records even when every rational transition is retained.')
note('Answer for the existing interaction',
     'The full three-arm exchange cannot determine a common transverse origin by itself. Its joint steps leave two independent signs at the prime three unchanged. Even if the steps act pointwise in a relativistic model, whole groups of participating fields can move sideways together without changing any longitudinal clock.')
heading('What can be recovered')
p('On a connected group of labels we can measure an inconsistent spatial placement by commuting the exchange with a proposed transverse modular clock. The outcome is a weighted sum of squared differences of positions. It vanishes exactly for common placement within that group.')
p('The entropy comparison needs less than a reconstruction of space. One may vary the cuts by group and bound a single joint receiver, even when it reads entangled signals. If the physical wedge coordinates differ by independent boosts and shifts that the allowed cuts can represent, this gives')
equation(r'I(X;Y)\,\ln 2\ \leq\ 2\pi\,{\cal C}\ \leq\ \frac{2\pi R\,\overline{E}_{\rm phys}}{\hbar c}.',18)
p('The first inequality follows from modular theory. The second requires a comparison with physical localization and energy. A common origin and a common modular dilation alone are insufficient for that comparison.')
table([('Question','Finding','Pages'),
       ('What can the exchange move?','Two exact tags and a finite orbit test','2-5'),
       ('Can all primitive labels agree?','A conditional rigidity theorem','6'),
       ('What would a transverse clock see?','A relative displacement on each edge','7-9'),
       ('How much energy must we count?','A joint bound with adjustable cuts','10-12'),
       ('Can one dilation fix physical time?','A compact pulse with unbounded tails','13-15')],
      [202,244,U-446],right=[2],row=22)
p('The final page separates the algebraic statements from the physical inputs. The comparison models are free fields used to test uniqueness. No new gravitational dynamics or equilibrium entropy formula is assumed.')
end([('Paired clocks',pair(1)),('Original exchange',contact(3)),('Bekenstein (1981)',bek),('Casini (2008)',casini)])


begin(2,'Input    /    Which interaction is being tested?','Keep all the rational arrows',
      'Use the trace-weighted operator from the matter program. Dropping small terms could create artificial disconnected sectors. The following separation holds before any truncation.')
p('An arithmetic record consists of a real coordinate <i>x</i> and a finite adèle <i>y</i>. Write <i>L</i><sub>j</sub> for the least common multiple through <i>j</i>. The arithmetic window and its trace and state laws are')
equation(r'{\cal U}=\{0<x\leq 1,\ y\in L_{\lfloor 1/x\rfloor}\widehat{\mathbb{Z}}\},\qquad'
         r'd\tau=\frac{dx\,dy}{V},\qquad d\psi=\frac{dx\,dy}{Zx}.',16.2)
p('The finite measure is Haar measure on the profinite integers. The constants <i>V</i> and <i>Z</i> normalize the two laws. The partial isometry <i>w</i><sub>q</sub> multiplies both coordinates by the positive rational <i>q</i> when both endpoints belong to the window. Use three arms in the state ρ = ψ <font name="Math">⊗</font> τ <font name="Math">⊗</font> ψ. Set')
equation(r'J_q=w_q\otimes w_q\otimes w_{1/q^2},\qquad'
         r'h_q=\tau(w_q^*w_q),\qquad \lambda_q=h_q^2 h_{q^2},',16)
equation(r'G=\sum_{q>1}\lambda_q(J_q+J_q^*),\qquad 0<\lambda_q,\qquad \Vert G\Vert<0.0224.',16)
p('The sum converges in operator norm. Each term preserves the simultaneous marked time because the three logarithmic increments sum to zero. This clock differs from both the product-state flow of ρ and the vacuum flow of a spacetime wedge.')
heading('Two ways to use the same exchange')
p('<b>A localized apparatus.</b> The existing interval embedding represents the arithmetic operators in a selected current net. It gives a contact <i>G</i><sub>loc</sub> with the prescribed state. Its position on that line has already been chosen. The existence proof makes no uniform energy estimate for the entire sharp apparatus.')
p('<b>A current multiplicity.</b> In the homogeneous comparison, the arithmetic Hilbert space of ρ supplies the internal directions of a current. The earlier generator was the second quantization of <i>p</i>(1 + π<sub>ρ</sub>(<i>G</i>)). Here we test which other geometric actions can be obtained from these directions. A free-field realization of the matrix π<sub>ρ</sub>(<i>G</i>) does not identify that generator with physical time.')
note('Scope',
     'We grant the continuous fluctuation limit throughout. The recurrent reference clock on the finite arithmetic corner by itself cannot supply a proper standard half-sided modular inclusion.')
end([('Window and weights',contact(3)),('Norm estimate',contact(14)),('Interval embedding',detect(20)),('Current multiplicity',contact(9)),('Limit',em(16))])


begin(3,'Exact invariants    /    Every rational step','Two signs survive the whole interaction',
      'A sign can be read from the first nonzero digit of a 3-adic integer. This works even when the rational multiplier changes its valuation.')
p('For a nonzero 3-adic number <i>y</i>, remove the power of three, including negative powers. Its remaining unit is 1 or 2 modulo three. Assign the signs +1 and −1 respectively. Write this multiplicative character as χ(<i>y</i>). Apply it to the component at three of each finite record. Zero components have measure zero.')
equation(r'S_{12}=\chi(y_1)\chi(y_2),\qquad S_3=\chi(y_3).',17)
p('On a joint step the first two signs each acquire χ(<i>q</i>). The third acquires χ(<i>q</i>)<super>−2</super>. Thus both displayed operators commute with every <i>J</i><sub>q</sub> and its adjoint, hence with <i>G</i> and its full evolution. The source and range restrictions depend only on the real coordinates and valuations. The two signs are independent fair bits even conditional on that entire information, including the allowed orbit.')
note('What can be separated experimentally',
     'The signs are part of the original position records. They need not be recoverable from the single number read out by a pulse. The second sign survives even separate access to all third-arm factors of the interaction, since every such factor acts by a square.')
heading('Both signs occur on active records')
p('Use the following positive-measure part of the earlier two-site calculation. The finite gcd uses the smaller valuation at each prime. Take')
equation(r'\frac{1}{3}<x_1,x_2\leq\frac{2}{3},\quad \max(x_1,x_2)>\frac{1}{2},\quad'
         r'\frac{3}{4}<x_3\leq1,\quad {\rm gcd}(y_1,y_2)=2,\quad 9\mid y_3.',15.7)
p('A step has denominator dividing two and lies between √<i>x</i><sub>3</sub> and 1/max(<i>x</i><sub>1</sub>, <i>x</i><sub>2</sub>). Exactly 1 and 3/2 are possible. At 3/2 the first two records reach the top shell. The third lands in the second with an even integral finite component. The generator on each such pair is the same off-diagonal matrix.')
equation(r'\lambda_{3/2}\simeq0.0056134599,\qquad'
         r'\rho({\rm source})=\frac{(\log(2)/3-\log(3/2)/6)\log(4/3)}{36\,VZ^2\zeta(2)}'
         r'\simeq0.00140523.',15)
p('The first two finite coordinates contribute 1/(4ζ(2)) and the third contributes 1/9. The remaining factors are real integrals with the two state densities and one trace density. Each value of the third sign carries half of the stated source probability, about 0.00070261.')
end([('Original pair calculation',contact(18)),('All rational weights',contact(14)),('Independent slices',detect(11))])

c.save()
with fitz.open(tmp/'body.pdf') as pdf:
    for pg,rect,data in formulas:
        with fitz.open(stream=data,filetype='pdf') as src:
            pdf[pg].show_pdf_page(rect,src,0)
    pdf.save('common-origin.pdf',garbage=4,deflate=True,use_objstms=1)
with fitz.open('common-origin.pdf') as pdf:
    for pg in pdf:
        assert len(pg.get_links())>=3 and '\ufffd' not in pg.get_text()
        assert all(ch[1] for span in pg.get_texttrace() for ch in span['chars']),pg.number+1
scratch.cleanup()
