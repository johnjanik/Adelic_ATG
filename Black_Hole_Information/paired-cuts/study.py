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
p('These proposals leave the original state, Dirac operator and all first-cut algebras unchanged. Neither construction establishes a microscopic Hamiltonian.')
heading('Opposite weights alone do not imply joint translations')
p('Conjugate the reciprocal evolution alone by the Fock lift of multiplication by exp(<i>i</i> sin <i>k</i>). This unitary commutes with δ and <i>J</i>, hence preserves <i>M</i> and the opposite inclusion property at zero. If the new generator commuted strongly with <i>P</i>, page 7 applied on a single channel would make it a constant times 1/<i>p</i>. But its imaginary powers differ from reverse shifts by exp(<i>i</i>[sin <i>k</i> − sin(<i>k</i> + <i>s</i>)]), a nonconstant phase for generic <i>s</i>.')
end([('Standardness, p. 12',em(12)),('Primitive cells, p. 17',em(17)),('Earlier extension, p. 9',mod(9)),('Longo and Witten',lw)])


begin(4,'Joint localization    /    One algebra for both directions','Two opposite corners determine a product',
      'Take two strongly commuting positive translations on the same representation. Require the right wedge inclusion for increasing u and decreasing v, and opposite vacuum modular weights.')
p('Use natural units. Put <i>u</i> = <i>t</i> + <i>x</i>, <i>v</i> = <i>t</i> − <i>x</i>, with translations generated by <i>P</i><sub>+</sub> and <i>P</i><sub>−</sub> respectively. This labels a possible longitudinal spacetime. Define')
equation(r'M(u,v)={\rm Ad}\,[T_+(u)T_-(v)](M),\qquad K(u,v)=-\log\Delta_{M(u,v),\Omega}.',15.4)
p('For <i>a</i> &lt; <i>b</i> and <i>c</i> &lt; <i>d</i>, the right wedge with edge (<i>b,c</i>) is contained in the one with edge (<i>a,d</i>). The shared local algebra is their relative commutant.')
equation(r'{\cal A}_D=M(a,d)\cap M(b,c)^\prime,\qquad R_+=(b-a)/2,\quad R_-=(d-c)/2.',15)
def diamond():
    global y
    x0=M+116
    y0=y+82
    r=64
    mirror([(x0-r,y0),(x0,y0-r),(x0+r,y0),(x0,y0+r)])
    segment(x0-1.42*r,y0,x0+1.42*r,y0,grey,.8)
    segment(x0,y0-1.19*r,x0,y0+1.19*r,grey,.8)
    for x1,s0 in [(x0-r,'(a, d)'),(x0+r,'(b, c)')]:
        c.setFillColor(HexColor(teal))
        c.circle(x1,H-y0,3,stroke=0,fill=1)
        text(x1+(-4 if x1<x0 else 4),y0-9,s0,'SB',9,teal,'right' if x1<x0 else 'left')
    text(x0+7,y0-r-4,'t','SerI',12)
    text(x0+1.49*r,y0+4,'x','SerI',12)
    text(x0,y0+19,'D','SerI',15,teal,'center')
    text(M+247,y+28,'In the frame of equal widths','SB',10,teal)
    paragraph('The horizontal segment spans the widest spatial slice. The two wedges extend to the right from its endpoints. The shaded region is inside the first and spacelike to the second. Transverse directions are unrestricted.',M+247,y+42,U-247,'Ser',12.2,15.8)
    y+=167
diamond()
p('At any intermediate <i>v</i> the translated first-ray interval lies in this intersection by nesting. The interval current supplies nonzero signals with cyclic vacuum.')
heading('A clock difference')
p('On the common smooth domain for the boost and translation representation, the opposite dilation laws give <i>K</i>(<i>u,v</i>) = <i>K</i>(0,0) − 2π<i>uP</i><sub>+</sub> + 2π<i>vP</i><sub>−</sub>. Consequently')
equation(r'\frac{K(a,d)-K(b,c)}{4\pi}=R_+P_+ + R_-P_-\equiv B_D.',18)
p('The right side is positive by joint spectral calculus. Use the equality on smooth vectors and closure from that core.')
heading('A weaker result even without commutation')
p('Two steps from zero give <i>M</i>(<i>b</i>,0) <font name="Sans">⊂</font> <i>M</i> <font name="Sans">⊂</font> <i>M</i>(0,<i>d</i>) for <i>b,d</i> &gt; 0. Each step gives its own modular identity. Subtract them on vectors in the common domains. The same sum of expectations and page 5 bound hold for this one nested pair with <i>a</i> = <i>c</i> = 0. An order-independent spacetime action would still need commutation.')
end([('Original chiral intervals',em(12)),('Null translations',mod(9)),('One-direction bound',prev(2))])


begin(5,'Information    /    One joint receiver','The bound includes entangled messages',
      'Localization requires a condition on each exterior wedge. Adding two separately measured channel capacities would miss information in their correlations.')
p('Write <i>L</i> = <i>M</i>(<i>a,d</i>) and <i>N</i> = <i>M</i>(<i>b,c</i>). For each signal vector Ψ let <i>D</i><sub>L</sub> be its relative entropy against Ω on <i>L</i>, in nats. Use vectors cyclic and separating at both wedges, with finite indicated entropies and common domains for the logarithmic identities on pages 4-5. Smooth finite-energy examples below can also be treated by approximation.')
heading('First bound the distinction from vacuum')
p('The relative modular identity for a vector state gives the mean full modular generator as the difference of its two complementary relative entropies. Subtracting the two identities and applying monotonicity gives')
equation(r'4\pi\langle B_D\rangle_\Psi=D_L-D_{L^\prime}-D_N+D_{N^\prime},',16.3)
equation(r'2D_{{\cal A}_D}\ \leq\ D_L+D_{N^\prime}=4\pi\langle B_D\rangle_\Psi+D_{L^\prime}+D_N.',16.3)
p('Exact vacuum agreement on <i>L</i>′ and <i>N</i> removes the last two terms. A unitary in the joint algebra has this property. For approximate localization keep the two terms as a correction. Convexity extends the resulting estimate to mixtures of such vectors with the averaged budget.')
heading('Then bound a message observed in the region')
p('Let label <i>X</i> select the localized vectors with fixed probabilities. Let ρ be the average signal and ω the vacuum on the common algebra. Donald’s identity splits average relative entropy into Holevo information and the relative entropy of ρ. Data processing for any one receiver gives')
equation(r'I(X;Y)\,\ln 2\ \leq\ \chi_D\ \leq\ 2\pi\,\langle B_D\rangle_{\rho}-D(\rho\Vert\omega).',16.8)
p('Here the mean of <i>B</i><sub>D</sub> is evaluated using the specified global preparations. Any side information that carries the message must be included. For imperfect localization add half the mean exterior correction from the preceding display.')
note('Why the receiver matters',
     'A phase bit can be encoded in two quantum systems whose individual marginal states are identical across messages. The proof above uses their joint algebra. A bound based solely on the two marginal message informations would incorrectly assign zero bits to this example.')
end([('Relative modular identity',note_link('trace-test',11)),('Information and ensembles',prev(3)),('Longo and Xu',longoxu)])


begin(6,'Reconstruction    /    Separating the two modular weights','How much can one clock difference fix?',
      'The modular dilation lets us extract the two weighted translation generators. It does not require assigning a number of metres to an arithmetic cut.')
p('Set <i>z</i> = exp(2π<i>s</i>) with <i>s</i> nonzero and conjugate <i>B</i><sub>D</sub> by the vacuum modular flow of <i>M</i>(0,0). The same action on translations is obtained at either corner. Write the resulting operator as <i>B</i>(<i>s</i>). On the common core,')
equation(r'B(s)=z^{-1}R_+P_++zR_-P_-,',16)
equation(r'R_+P_+=\frac{zB_D-B(s)}{z-z^{-1}},\qquad'
         r'R_-P_-=\frac{B(s)-z^{-1}B_D}{z-z^{-1}}.',17)
p('For joint spacetime translations these expressions must be positive, strongly commuting after closure and independent of the test parameter. These are necessary diagnostics. The calculation presupposes the translated wedge relation on page 4.')
note('Test on the original cuts',
     'Every difference made from the original cylinder cut clocks is proportional to the second quantization of a channel function times p. It has only the first modular weight. The second extracted component is identically zero. Pairing with a commutant simply negates a full modular generator. The construction on page 2 uses additional structure of the marked profiles.',True)
heading('The frame defined by the region')
p('Change coordinates by <i>u</i>′ = exp(−η)<i>u</i>, <i>v</i>′ = exp(η)<i>v</i>. The generators acquire inverse factors. Both products in the recovery formula are invariant. Equal widths select')
equation(r'\eta=\frac{1}{2}\log\frac{R_+}{R_-},\qquad R_{\parallel}=\sqrt{R_+R_-},\qquad'
         r'H_D=e^\eta P_++e^{-\eta}P_-.',16)
equation(r'B_D=R_{\parallel}H_D,\qquad \langle H_D\rangle=e^\eta E_+ + e^{-\eta}E_-\ \geq\ 2\sqrt{E_+E_-}.',16)
p('The last expression is the rest energy of the mean longitudinal momentum when both means are positive. Equality needs <i>R</i><sub>+</sub><i>E</i><sub>+</sub> = <i>R</i><sub>−</sub><i>E</i><sub>−</sub>. In the equal-width frame the spatial interval has radius <i>R</i><sub><font name="Sans">∥</font></sub>. One cannot insert a smaller energy from another frame while holding that interval fixed.')
end([('Modular translations',em(14)),('Longitudinal tests',note_link('fronts',17)),('Earlier physical comparison',prev(8))])


begin(7,'Compatibility    /    Which cuts must persist?','What the arithmetic cuts constrain',
      'For the free extension there is a precise difference between requiring a common flat wedge and requiring all independently displaced residue channels to be preserved.')
heading('Flat cuts leave a channel operator free')
p('First assume the new translations are second quantizations, commute strongly with the first translations and have the opposite modular weight. On one particle the earlier modular response calculation gives')
equation(r'Q=\frac{A}{4p},\qquad A\geq 0\quad{\rm on}\ L^2(X,\nu),\qquad'
         r'(P+Q)^2-(P-Q)^2=A.',16)
p('Indeed 4<i>PQ</i> is defined by joint spectral calculus. Its bounded resolvent is decomposable in <i>p</i> and invariant under translations of log <i>p</i>. Taking matrix elements on a countable dense set makes it constant almost everywhere. This gives the asserted operator, including its domain.')
p('Any such <i>A</i> commuting with real conjugation works for inclusion at every constant cut. In its real spectral representation apply the reflection of page 3 with κ = λ/4 on the positive spectrum. The zero part acts trivially. When the kernel vanishes the same unitary reflection argument gives standardness.')
heading('Independent cuts force a multiplication operator')
p('Require the backward evolution <i>V</i> at every positive time to preserve each cylinder cut by inclusion. For a cylinder <i>B</i>, its complement <i>C</i> and a fixed cut <i>s</i> on <i>B</i>,')
equation(r'V(M_B[s]\otimes 1)V^*\ \subseteq '
         r'\bigcap_t (M_B[s]\ \overline{\otimes}\ M_C[t])=M_B[s]\otimes 1.',15.4)
p('The tail on <i>C</i> commutes with every bounded interval. Their Weyl operators act irreducibly, so the tail is scalar. Normal slice maps give the intersection. Taking all <i>s</i> now gives inclusion for the full type I factor on <i>B</i>. Interchanging <i>B</i> and <i>C</i> and taking commutants gives equality.')
p('Since <i>V</i> fixes the vacuum, it preserves the closed subspace generated from it by the factor on <i>B</i> in both directions. Restrict to one particle. Every cylinder projection reduces the evolution, hence also <i>A</i>. These projections generate the maximal abelian multiplication algebra. It follows that <i>A</i> is multiplication by a nonnegative measurable function.')
note('An additional restriction with a measurable consequence',
     'If the unmarked one-particle line of constant channel profiles must also be invariant at all times, the multiplier is scalar. Apply its resolvent to the constant function. The cylinder condition by itself still permits the different scales of page 3.')
end([('Tail argument',mod(8)),('Flat cuts',mod(9)),('Marked multiplicity',em(17)),('Half-line endomorphisms',lw)])


begin(8,'Transverse symmetry    /    A necessary spectrum test','A sharp obstruction to plain reversal',
      'One exact transverse Lorentz symmetry already rules out the simplest reciprocal construction as a physical translation pair in higher dimension. The test applies on the entire Hilbert space.')
note('Necessary condition',
     'Suppose the proposed translations extend to a strongly continuous Poincaré representation with at least one transverse spatial direction. On the positive spectral subspace of <i>P</i><sub>+</sub>, every spectral measure of 4<i>P</i><sub>+</sub><i>P</i><sub>−</sub> must be absolutely continuous with respect to Lebesgue measure.')
heading('A proof using one null rotation')
p('Write <i>A</i><sub>tot</sub> = 4<i>P</i><sub>+</sub><i>P</i><sub>−</sub>. Choose a transverse momentum <i>K</i><sub>y</sub>. Normalize the null rotation <i>U</i><sub>s</sub> fixing <i>P</i><sub>+</sub> so that the transformed transverse component is <i>K</i><sub>y</sub> + <i>sP</i><sub>+</sub>. The translation law gives')
equation(r'U_s^* A_{\rm tot} U_s=A_{\rm tot}+2sP_+K_y+s^2P_+^2.',17)
p('Let <i>B</i> be any Lebesgue null Borel set. For a vector ψ supported on <i>P</i><sub>+</sub> &gt; 0 integrate the squared norm below over any bounded parameter interval. The joint translation spectral measure μ of ψ gives')
equation(r'\int_{-T}^T\Vert 1_B(A_{\rm tot}) U_s\psi\Vert^2\,ds='
         r'\int d\mu(a,p,k)\int_{-T}^T 1_B(a+2spk+s^2p^2)\,ds=0.',15)
p('At every <i>p</i> &gt; 0 the quadratic is nonconstant. Away from its single turning point it has locally Lipschitz inverse branches, so the preimage of the null set has measure zero. Tonelli gives the equality. Strong continuity forces zero at <i>s</i> = 0. No assumption about how rotations act on particle number enters.')
heading('Consequences for arithmetic channels')
p('On the one-particle subspace of plain reversal, <i>A</i><sub>tot</sub> = 4. The entire subspace violates the test. The same holds for any eigenvector of the channel operator, including one from a nonzero finite-dimensional reducing subspace. Mixing particle sectors by a putative rotation cannot repair this. A continuous spectrum for the total energy alone is insufficient.')
p('There is also a finite-band estimate. For a unit vector supported on <i>p</i> ≥ <i>p</i><sub>0</sub> &gt; 0 and a target interval of width 2ε, completing the square bounds the inner integral by 2√(2ε)/<i>p</i><sub>0</sub>. This caps the average return probability on [−<i>T</i>, <i>T</i>] by √(2ε)/(<i>Tp</i><sub>0</sub>).')
p('A diffuse multiplication operator on the full mark space can pass this necessary test. Neither passing it nor taking finer and finer partitions establishes a spatial interpretation.')
end([('Null rotation convention',note_link('ward',13)),('Channel extension',mod(9)),('Other propagation tests',note_link('fronts',17))])


begin(9,'Four spacetime dimensions    /    Existence by comparison','A realization with transverse motion',
      'The continuous mark space can support ordinary relativistic fields. We use them as comparison models to test what the original arithmetic data determine.')
heading('Keep the marked Hilbert space')
p('Partition <i>X</i> into two positive-measure cylinder sets <i>X</i><sub>1</sub> and <i>X</i><sub>2</sub>. Each is diffuse, even though every fixed resolution is finite. For each species choose a real unitary identification <i>Y</i><sub>j</sub> from its complex channel space onto functions of two transverse position coordinates <i>y</i>. Real means that it intertwines conjugation. Use the Fourier transform in <i>y</i> for transverse momentum <b>k</b>.')
equation(r'L^2(X_j,\nu)\ \ \longrightarrow\ \ L^2(\mathbb{R}^2,d^2y),\quad'
         r'A_j=m_j^2-\nabla_y^2,\qquad q_j=\frac{m_j^2+|\mathbf{k}|^2}{4p}.',16)
p('Take positive masses and independent free neutral scalar fields. The two generators are <i>p</i> and <i>q</i><sub>j</sub>. Energy is their sum. The spatial translation along <i>x</i> has generator their difference in the convention of page 4. The squared energy minus squared spatial momentum is the mass squared. Changing variables on the positive mass shell gives d<i>p</i>/<i>p</i> times d²<b>k</b> up to an overall constant.')
heading('The first wedge is exactly the given algebra')
p('By the scalar Bisognano-Wichmann theorem the vacuum wedge group scales <i>p</i> as on page 2. Modular conjugation acts by conjugating and reversing <b>k</b>, hence simply by conjugation in <i>y</i>. Use the real scalar field convention for the Weyl subspaces. The two modular operators specify the same real standard subspace through the fixed space of the Tomita operator. Second quantization therefore gives the original wedge <i>M</i> and all its first null translates.')
p('Pull everything back through the identifications. All original cylinder cuts, the arithmetic states and their clocks remain the given operators. The new evolution preserves flat cuts and may fail on other cuts. We have supplied an interpretation of the channels, with no inference that it realizes the ATG metric as physical distance.')
note('Even the stronger cylinder requirement has a realization',
     'Alternatively split each species into two diffuse parts. Identify these with the real cosine and sine components on a transverse momentum half-plane. For component functions <i>h,r</i> use (<i>h</i> ± <i>ir</i>)/√2 at opposite momenta. Choose measure-class charts with square-root density factors. Then conjugation has the required form, and <i>A</i> multiplies by the same scalar on both components. All cylinder cuts satisfy page 7. Here the marks label momentum data.')
end([('Bisognano and Wichmann (1975)',bw),('Null planes',mtw),('Primitive cylinders',em(17)),('Flat cuts',mod(9))])


begin(10,'First ambiguity    /    The energy assignment','The same marked pulse can cost 2 or 3',
      'Hold the original null experiment fixed, including its unit pulse energy. Changing the extension changes the total energy in the same equal-width frame.')
p('Use a proper subcylinder of <i>X</i><sub>2</sub> of positive measure. In the position chart of page 9 send its normalized indicator to the profile <i>g</i> below. This is possible by completing real orthonormal bases. Equivalently map the conditional measure of the cell to <i>g</i>² d²<i>y</i> on the unit disk, and its complement within the species to a positive probability density outside. Use the square root of each density with the corresponding normalization.')
equation(r'f(u)=\sqrt{\frac{105}{2\pi}}\,\left(\frac{1}{4}-u^2\right)_+^2,\qquad'
         r'g(y)=\sqrt{\frac{5}{\pi}}\,(1-|y|^2)_+^2.',17)
p('Take the current Weyl pulse with vector ξ(<i>p,y</i>) = <i>ip</i> <i>F</i>(<i>p</i>) <i>g</i>(<i>y</i>), where <i>F</i> is the Fourier transform of <i>f</i> with kernel exp(<i>ipu</i>) and no prefactor. Use vacuum Weyl expectation exp(−||ξ||²/2), so the mean of a second-quantized energy is its one-particle quadratic form on ξ. Parseval and radial integration give')
equation(r'E_+=\pi\!\int |f^\prime|^2du=1,\qquad \pi\!\int f^2du=\frac{1}{12},\qquad'
         r'\Vert g\Vert^2=1,\qquad \Vert\nabla g\Vert^2=\frac{20}{3}.',15.5)
p('For a scalar channel multiplier κ this puts <i>E</i><sub>−</sub> at κ/12. In the transverse position model one obtains instead')
equation(r'E_-=\frac{\pi}{4}\int f^2du\,\langle g,A_2g\rangle=\frac{m_2^2+20/3}{48}.',16)
table([('Extension on the occupied cell','First energy','Opposite energy','Total'),
       ('Longitudinal, κ = 1','1','1/12','13/12'),('Longitudinal, κ = 4','1','1/3','4/3'),
       ('Scalar field, mass squared 124/3','1','1','2'),
       ('Scalar field, mass squared 268/3','1','2','3')],[222,93,112,U-427],row=22)
p('Keep the other species at mass squared 124/3. This changes a mass ratio. The signal remains the same vector in the original interval algebra. In spacetime it can be obtained by smearing the field with −<i>f</i>′(<i>u</i>)<i>g</i>(<i>y</i>)δ(<i>v</i>), up to the field normalization. Smooth narrow approximations to δ have bounded Fourier factors tending to one. The finite moments above give energy-norm convergence by domination.')
p('This comparison keeps the first data fixed. Once both translations and their common coordinate convention are fixed, their sum is fixed. The next comparison keeps even that sum unchanged.')
end([('Original polynomial',prev(5)),('Weyl convention',mod(3)),('Interval localization',em(12)),('Scalar wedge theorem',bw)])


begin(11,'Second ambiguity    /    What all longitudinal clocks miss','Moving one field sideways',
      'Fix a relativistic model with two independent scalar species of equal positive mass. Keep exactly the same state preparation on the marked Hilbert space in every comparison.')
p('Let <i>Y</i><sub>0</sub> be the fixed Fock identification of page 9 and let <i>D</i><sub><i>l</i></sub> translate species 2 alone by a distance <i>l</i> ≥ 0 in the first transverse direction. Use the same ordinary free field net <i>F</i> in the target space. Change how its bounded regions <i>O</i> are identified with arithmetic observables by setting')
equation(r'Y_\ell=D_\ell Y_0,\qquad {\cal B}_\ell(O)=Y_\ell^*{\cal F}(O)Y_\ell.',17)
p('The vacuum is fixed. The partial translation commutes with every spacetime translation and the longitudinal boost. Both species occupy every longitudinal wedge independently. The shift acts tangentially to those wedges, so it preserves their algebras as sets. Their pullbacks and their modular operators coincide for every <i>l</i>, including both half-sided inclusions and all corner differences.')
equation(r'M_\ell(u,v)=M_0(u,v),\qquad P_{\pm,\ell}=P_{\pm,0},\qquad H_\ell=H_0.',15.5)
p('All original arithmetic records remain fixed as operators. The shifted description changes their physical placement. This comparison also works in the momentum charts of page 9, in which the opposite evolution respects all the original cylinder cuts.')
def offsets():
    global y
    bar(M,y,U,179,faint)
    def ring(a,b,r,col,width=1.25,fill=None):
        c.setLineWidth(width);c.setStrokeColor(HexColor(col))
        if fill: c.setFillColor(HexColor(fill))
        c.circle(a,H-b,r,stroke=1,fill=bool(fill))
    unit=18
    for i,z in enumerate([M+U*.25,M+U*.75]):
        t=y+91
        text(z,y+17,['Same centre','Four units apart'][i],'SB',9.2,ink,'center')
        for h in (-1,1):segment(z-88,t+unit*h,z+88,t+unit*h,grey,.75)
        for u in [z-2*i*unit,z+2*i*unit]:
            ring(u,t,unit,teal,1.4,pale)
        c.setDash([3,2])
        ring(z,t,unit*(1+2*i),orange,1.55)
        c.setDash([])
        for u in set([z-2*i*unit,z+2*i*unit]):
            ring(u,t,1.65,teal,.4,teal)
        text(z,y+166,'radius '+str(1+2*i)+'     /     half-width 1','SB',9.25,orange,'center')
    segment(M+U*.5,y+19,M+U*.5,y+159,line,.8)
    y+=185
offsets()
p('A spatial section through two unit balls. The horizontal lines bound the same longitudinal slab in both pictures. The dashed circle gives the smallest enclosing sphere in section.',7,11.6,14.8)
note('What changes physically',
     'If one forgets the arithmetic labels, these are unitarily equivalent field theories. The ambiguity concerns the size of one fixed marked preparation. Moving its state and detectors together with the chart would answer a different question.',True)
end([('Transverse mark space',em(17)),('Constant cuts',mod(9)),('Scalar fields',bw),('Null localization',mtw)])


begin(12,'A fixed preparation    /    The sharp radius calculation','The exact radius at fixed energy',
      'Use a second preparation for this test. In the unshifted realization apply the same local impulse to the two fields at time zero. Define the arithmetic vector once, using the unshifted chart.')
equation(r'\Psi=Y_0^* e^{i\phi_1(F)}e^{i\phi_2(F)}\Omega,\qquad'
         r'F(\mathbf{x})=C(1-|\mathbf{x}|^2)_+^2,\qquad C^2=\frac{3465}{128\pi}.',15.1)
p('Here φ is the canonically normalized field on a time slice. Its exponential shifts the conjugate momentum by <i>F</i>, leaving the field unchanged. Vacuum-subtracted energy per species and the mean spatial momentum are')
equation(r'E_j=\frac{1}{2}\int_{\mathbb{R}^3} F^2\,d^3x=2,\qquad'
         r'\langle\mathbf{P}_j\rangle=0,\qquad E=4.',16.5)
p('Indeed the radial integral of <i>r</i>²(1 − <i>r</i>²)<super>4</super> from zero to one is 128/3465. The mean spatial momentum vanishes because the classical field displacement is zero on this slice. These compact profiles admit smooth approximations in the free energy norm. The example uses the continuous Hilbert space, with no assumption of a finite microscopic preparation protocol.')
heading('Why no smaller ball can work')
p('Define the radius as the infimum over centres of balls at time zero outside whose causal diamonds the state agrees with vacuum on the spacelike complement. In chart <i>l</i> the two impulses occupy unit balls at 0 and <i>l</i> in the transverse direction. A ball containing both works by locality, allowing arbitrarily small enlargement at its boundary.')
p('Any omitted open piece of either ball contains a momentum Weyl detector of that species. Its vacuum expectation is nonzero and the impulse multiplies it by exp(<i>i</i>∫<i>Fh</i>), with the profile centred on that species. Choose a real test <i>h</i> supported there and rescale to obtain a nontrivial phase. Thus both balls must be covered. Their outermost points force the diameter, and the midpoint achieves it.')
equation(r'R_{\min}(\ell)=1+\ell/2,\qquad R_{\parallel}=1\quad{\rm for\ every}\ \ell\geq 0.',16)
with open('registration.csv',encoding='utf8') as f:
    reports=list(csv.DictReader(f))
table([('Offset','Energy','Radius','Slab ceiling, bits','Ball ceiling, bits')]+
      [(r['offset'],r['energy'],r['min_radius'],format(float(r['longitudinal_bits']),'.3f'),
        format(float(r['sphere_bits']),'.3f')) for r in reports if r['offset'] in ('0','2','8')],
      [65,72,80,141,U-358],row=20)
p('These ceilings evaluate 2π times energy times the indicated length divided by ln 2. They are budgets for localized ensembles of that mean energy. A single fixed impulse carries no label by itself.',6,11.8,15)
end([('Two-cut identity',note_link('trace-test',11)),('Weyl conventions',mod(3)),('Physical entropy comparison',prev(8))])


begin(13,'Distinguishing the models    /    A new spatial direction','A transverse wedge resolves the shift',
      'The comparison identifies a specific missing experiment. A vacuum modular generator for a wedge facing the displaced direction measures the relative displacement of the two species.')
p('Take the right wedge in the chosen transverse coordinate <i>y</i>, with <i>y</i> &gt; |<i>t</i>|. Write <i>K</i><sub>y</sub><super>(<i>l</i>)</super> for its full vacuum modular generator pulled back using chart <i>l</i>. Here <i>K</i> denotes a modular generator, distinct from the momentum component on page 8. Shifting a right wedge edge forward by a spatial distance <i>b</i> subtracts 2π<i>bH</i> from its generator, by the equal-time version of page 4.')
p('Pullback by the partial translation moves just the second edge backwards by <i>l</i>. Factorization of the vacuum across the two fields therefore gives on smooth vectors')
equation(r'K_y^{(\ell)}-K_y^{(0)}=2\pi\ell\, H_2,\qquad'
         r'\langle K_y^{(\ell)}-K_y^{(0)}\rangle_\Psi=4\pi\ell.',16.6)
p('This uses a transverse wedge tied to a common origin. A difference of two parallel transverse clocks would cancel the shift again. An alternative test uses the known spatial support of a local perturbation.')
heading('Recovering the size of the two impulses')
p('For each unit direction <b>n</b> consider all exterior wedges <b>n</b>·<b>x</b> &gt; <i>b</i> + |<i>t</i>|. Let <i>h</i>(<b>n</b>) be the infimum of thresholds <i>b</i> for which the signal agrees with vacuum on that wedge. In a physical local net any candidate ball of centre <b>c</b> and radius <i>R</i> enclosing the signal must satisfy')
equation(r'h(\mathbf{n})\leq \mathbf{n}\cdot\mathbf{c}+R,\qquad'
         r' R\geq\inf_{\mathbf{c}}\sup_{|\mathbf{n}|=1}\left[h(\mathbf{n})-\mathbf{n}\cdot\mathbf{c}\right].',16.3)
p('For the impulses the detector proof gives <i>h</i>(<b>n</b>) = 1 + max(0, <i>l n</i><sub>y</sub>). The two opposite transverse tests force 1 + <i>l</i>/2. The midpoint realizes this bound in every direction. For general states agreement on separate exterior wedges need not determine their joint correlations. We assert only the displayed lower bound in that case.')
note('An arithmetic test of common placement',
     'Fix the species swap defined in the unshifted chart. In the shifted model it sends a local impulse on species 1 to species 2 displaced by <i>l</i>. Requiring this particular operation to be internal to every small physical region would force <i>l</i> = 0. Its availability on the mark space alone says nothing about that spatial property.')
end([('Scalar wedge theorem',bw),('Placed interactions',note_link('fronts',15)),('Transverse symmetry',note_link('ward',13))])


begin(14,'Physical interpretation    /    Exact scope of the result','When the physical coefficient follows',
      'Recovering the smallest ball is a stronger goal than bounding a signal already known to fit in a ball. A physical upper bound on the product would suffice.')
heading('From a physical ball to the longitudinal estimate')
p('Suppose the clocks are physical vacuum wedge clocks in a common rest frame. Suppose all preparations and the receiver are localized in the causal diamond of a ball of radius <i>R</i>, with the exterior and regularity conditions of page 5. The diamond fits in the slab between the two opposite wedges at spatial coordinates −<i>R</i> and <i>R</i> along one axis through its centre. In coordinates <i>ct</i> ± <i>x</i> the two half-widths are <i>R</i>.')
equation(r'B_D=R\,\frac{H_{\rm phys}}{\hbar c},\qquad I(X;Y)\leq'
         r'\frac{2\pi R\,\overline{E}_{\rm phys}}{\hbar c\,\ln 2}\quad{\rm bits}.',17.4)
p('Energy here is the total above vacuum, including the energy of confinement and any records needed for the code. More generally the argument needs only a physical encoding with mean clock product at most <i>R</i> times this energy divided by <font name="Math">ℏ</font><i>c</i>. Exact reconstruction of the radius or the Hamiltonian separately is avoidable for this purpose.')
heading('From information to entropy')
p('For <i>N</i> equiprobable microstates and a decoder of error ε, Fano’s inequality gives the following finite statement. The binary entropy <i>h</i><sub>2</sub> is in bits.')
equation(r'(1-\varepsilon)\log_2 N-h_2(\varepsilon)\ \leq\ I(X;Y)\ \leq'
         r'\frac{2\pi R\,\overline{E}_{\rm phys}}{\hbar c\,\ln 2}.',16)
p('With an operational identification of thermodynamic entropy as <i>k</i><sub>B</sub> ln <i>N</i>, this gives the usual coefficient for perfect readout or to leading order along reliable growing codes. Faithful restrictions of the regular vectors on page 5 cannot themselves be perfectly distinguished in a finite experiment. A limiting code or a justified entropy comparison is substantive physical input.')
equation(r'\frac{S_{\rm th}}{k_{\rm B}}\ \leq\ \frac{2\pi R E_{\rm phys}}{\hbar c}'
         r'\qquad{\rm (conditional\ physical\ target)}.',16)
note('What remains to derive',
     'The inverse marked shift supplies a calculable longitudinal theory. Its sharp invariant fails the transverse test. More general pairs leave relative placement open. The next test is whether a single arithmetic matter interaction can generate transverse wedge measurements with a common origin and a controlled physical energy cost. A horizon area law would still require independent gravitational input.',True)
end([('Bekenstein (1981)',bek),('Casini (2008)',casini),('Longo and Xu',longoxu),('Earlier bound',prev(8)),('Area-law audit',note_link('area-law-audit',1))])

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
