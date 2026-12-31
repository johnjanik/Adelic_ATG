from pathlib import Path
from math import pi, log
import csv, tempfile
scratch=tempfile.TemporaryDirectory(prefix='atg-pair-')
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
c.setTitle("Can two null clocks measure a body?")
c.setAuthor("Adelic ATG · black hole information")
c.setSubject('Complementary modular inclusions, total energy and transverse size')
M=48; R=W-M; U=R-M
ink='#142D42'; teal='#096B63'; orange='#97411F'; grey='#435E70';line='#C9DAD9';pale='#EDF6F4';faint='#F5F7F9';light='#F9EFE8'
formulas=[]
revision='d52f503e8639dbfce058e5f36a0912d761e11be6'
url='https://github.com/johnjanik/Adelic_ATG/blob/'+revision+'/'
def note_link(name,page_num):
    if name in ('emergence','bekenstein','growth','modular'):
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
    text(R,36,'PAIRED CUTS   /   %02d  OF  14'%i,'SB',8.1,grey,'right')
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
    if y>765: print('overflow',page,round(y-765))
    segment(M,770,R,770)
    x=M
    for label,target in links:
        ww=text(x,787,label,'Sans',8.25,teal)
        segment(x,789,x+ww,789,teal,.4)
        c.linkURL(target,(x,H-792,x+ww,H-777),relative=0)
        x+=ww+14
    text(M,807,'Adelic ATG   /   Can two null clocks measure a body?','Sans',8.1,grey)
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

begin(1,'Result    /    Arithmetic information and physical size','Can two null clocks measure a body?',
      'A pair of complementary modular inclusions gives an energy-length product. Recovering the spatial extent of a body in three dimensions requires more geometric information.')
note('What the pair determines',
     'Work in the continuous representation of the marked arithmetic fluctuations. Once two commuting future null translations act on a common wedge, the vacuum clocks of two opposite corners measure energy times longitudinal half-width. A single receiver can decode at most')
equation(r'I(X;Y)\ \leq\ \frac{2\pi}{\ln 2}\,R_{\parallel}\,\overline{E}_D\quad{\rm bits}.',19)
p('The statement covers the localized signals on page 5, including correlations between directions. The energy is evaluated in the frame in which the two null widths are equal. No factorization of the signal into right and left messages is used.')
heading('What the arithmetic data supply')
table([('Input available','Consequence','Pages'),
       ('Marked shift and its inverse','An explicit second inclusion','2-3'),
       ('Both inclusions on one wedge','A joint bound and a clock test','4-6'),
       ('Full arithmetic cut family','Constraints on transverse motion','7-8'),
       ('One realization in four dimensions','An energy test for the same pulse','9-10'),
       ('Even a fixed pair of null translations','A remaining ambiguity in spatial radius','11-13')],
      [208,230,U-438],right=[2],row=24)
p('For the explicit four-dimensional example the total energy is four in natural units. Both null translations, every longitudinal wedge clock and the prepared vector stay fixed. The least enclosing radius on the common rest slice can nevertheless be any value from one upwards.')
note('Verdict',
     'The arithmetic construction permits a paired experiment. The current hypotheses do not require a unique pair, or identify a physical ball and its thermal states. The ordinary Bekenstein entropy bound remains conditional. The final page states exactly which comparison would suffice.', True)
end([('Earlier null bound',prev(1)),('Marked transport',em(10)),('Bekenstein (1981)',bek),('Casini (2008)',casini)])


begin(2,'The first direction    /    Where the other one could come from','Reversing a marked comparison',
      'The inverse of the marked shift has a concrete meaning on the one-particle space. Taking the commutant of a half-line alone cannot generate a second spacetime translation.')
p('On the original finite corner the arithmetic modular clock is recurrent. A proper standard half-sided inclusion cannot use that clock and a common cyclic separating vector. We retain the continuous fluctuation limit chosen in Foundations 38, with the normalized primitive residue space <i>X</i> and probability ν as multiplicity.')
equation(r'{\cal H}_1=L^2(X,\nu)\otimes L^2(\mathbb{R}_+,dp/p),\quad'
         r'P=p,\quad T_+(u)=e^{iuP_+},\quad P_+=d\Gamma(P).',15)
p('The symbol <i>p</i> denotes positive null momentum. In the vacuum Fock representation write <i>M</i> for the right half-line at zero. Its one-particle real subspace is the fixed space of <i>J</i>δ<super>1/2</super>. The vacuum modular group and conjugation on one particle are')
equation(r'(\delta^{it}\xi)(z,p)=\xi(z,e^{-2\pi t}p),\qquad (J\xi)(z,p)=\overline{\xi(z,p)}.',16)
p('The antiunitary <i>J</i> maps the real subspace to its symplectic complement. It sends <i>P</i> to itself. The reversal of translation parameters under <i>J</i> comes from conjugating the imaginary unit. It adds no momentum.')
heading('An extra operation already available on marked profiles')
p('In modular frequency <i>k</i> the marked transport is (<i>V</i><sub>s</sub><i>F</i>)(<i>k</i>) = <i>F</i>(<i>k</i> − <i>s</i>). Fourier transformation with kernel exp(<i>ik</i> log <i>p</i>) gives <i>V</i><sub>s</sub> = <i>P</i><super>is</super>. Pair each positive-frequency label with its adjoint, keeping the same channel label. Linear reversal of the frequency therefore gives')
equation(r'F(z,k)\mapsto F(z,-k),\qquad \xi(z,p)\mapsto\xi(z,1/p),\qquad'
         r'Q^{is}=V_{-s}\ \Longrightarrow\ Q=P^{-1}.',15.2)
p('Equivalently the reversal composes <i>J</i> with ordinary coefficient conjugation in the marked frequency basis. This uses the same transport convention as the selected first direction. It is distinct from additive Fourier self-duality of the arithmetic Dirac operator.')
note('The meaning of uniqueness',
     'If the second imaginary powers are required to equal the reverse marked shifts, this generator is unique by strong continuity and Stone’s theorem. The modular inclusion relations alone impose less. Page 3 exhibits the freedom.')
end([('Frequency convention, p. 10',em(10)),('Positive transport, p. 15',em(15)),('Continuous sector, p. 16',em(16))])


begin(3,'Opposite inclusion    /    Existence and freedom','A family on the same arithmetic records',
      'Even the requirement that the opposite evolution act half-sidedly at every residue-dependent cut permits inequivalent choices of the relative energy of the channels.')
p('Take any strictly positive finite-valued cylinder function κ on <i>X</i>. The measure d<i>p</i>/<i>p</i> makes the following reflection a unitary involution. Define the opposite energy by adding its one-particle value over all particles.')
equation(r'(L_\kappa\xi)(z,p)=\xi(z,\kappa(z)/p),\qquad Q=L_\kappa P L_\kappa=\kappa(z)/p,'
         r'\quad P_-=d\Gamma(Q).',15)
p('This prescription annihilates the vacuum. For momenta 1 and 2 with κ = 1 it gives 3/2, whereas inverting the total positive momentum on this state would give 1/3. The two second-quantized translations commute strongly.')
heading('Why this really gives a standard inclusion')
p('The reflection commutes with <i>J</i> and inverts δ. It therefore sends the fixed space of <i>J</i>δ<super>1/2</super> onto the fixed space of <i>J</i>δ<super>−1/2</super>. Its Fock lift <i>L</i> exchanges <i>M</i> and <i>M</i>′. Write <i>T</i><sub>−</sub>(<i>s</i>) = exp(<i>isP</i><sub>−</sub>). For <i>s</i> &gt; 0,')
equation(r'T_-(-s) M T_-(-s)^*=L\,[T_+(-s) M^\prime T_+(-s)^*]\,L^*\ \subsetneq\ M.',15.4)
p('The bracket is the reflected left half-line inclusion. Its gap contains the interval current algebra with cyclic vacuum. Conjugation preserves strictness and standardness. The modular weight is opposite to that of the first translation. Since <i>Q</i> acts separately on each channel, commuting with each original cut translation, the same inclusion holds for all cylinder cuts.')
heading('What distinguishes the alternatives?')
p('In frequency space the reflection acquires a factor exp(−<i>ik</i> log κ). The imaginary powers of <i>Q</i> acquire the phase κ<super>is</super>. Plain reversal selects κ = 1. As a comparison, take κ = 1 on the odd-odd primitive cell modulo two and 4 on the two other cells. This respects interchange of numerator and denominator. Relative values of 4<i>PQ</i> are now different between the cells. No common change of units removes the ratio.')
p('These extensions leave the original state, finite data, Dirac operator and all first-cut algebras unchanged. Their added actions differ. Neither construction establishes a microscopic Hamiltonian.')
end([('Standardness, p. 12',em(12)),('Primitive cells, p. 17',em(17)),('Earlier extension, p. 9',mod(9)),('Longo and Witten',lw)])

c.save()
with fitz.open(tmp/'body.pdf') as pdf:
    for pg,rect,data in formulas:
        with fitz.open(stream=data,filetype='pdf') as src:
            pdf[pg].show_pdf_page(rect,src,0)
    pdf.save('paired-cuts.pdf',garbage=4,deflate=True,use_objstms=1)
with fitz.open('paired-cuts.pdf') as pdf:
    for pg in pdf:
        assert len(pg.get_links())>=3 and '\ufffd' not in pg.get_text()
scratch.cleanup()
