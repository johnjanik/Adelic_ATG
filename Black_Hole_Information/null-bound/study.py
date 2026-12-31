from pathlib import Path
from math import pi, log
import csv, tempfile
scratch=tempfile.TemporaryDirectory(prefix='atg-bound-')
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
c.setTitle("A Bekenstein bound on the arithmetic null line")
c.setAuthor("Adelic ATG · black hole information")
c.setSubject('Two modular cuts, localized messages and the physical radius problem')
M=48; R=W-M; U=R-M
ink='#142D42'; teal='#096B63'; orange='#97411F'; grey='#435E70';line='#C9DAD9';pale='#EDF6F4';faint='#F5F7F9';light='#F9EFE8'
formulas=[]
revision='b29c7711d5842170d25f226336508c697f8ddb3c'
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
    if ll<M-2 or ll+w>R+2:print('width warning',ll,w,s)
    c.setFillColor(HexColor(col));c.setFont(font,size)
    c.drawString(ll,H-y,s)
    return w
def bar(x,t,w,h,color):
    c.setFillColor(HexColor(color));c.rect(x,H-t-h,w,h,fill=1,stroke=0)
def segment(x,y,x2,y2,col=line,lw=0.7):
    c.setLineWidth(lw);c.setStrokeColor(HexColor(col));c.line(x,H-y,x2,H-y2)
def paragraph(s,x,t,width,font='Ser',size=12.2,leading=16.1,col=ink):
    q=Paragraph(s,ParagraphStyle('s',fontName=font,fontSize=size,leading=leading,textColor=HexColor(col),spaceAfter=0))
    _,h=q.wrap(width,1000);q.drawOn(c,x,H-t-h);return h
def p(s,dy=8,size=12.2,lead=16.1):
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
    text(R,36,'NULL BOUND     /     %02d  OF  08'%i,'SB',8.1,grey,'right')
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
    style=ParagraphStyle('s',fontName='Ser',fontSize=12.1,leading=15.4,textColor=HexColor(ink))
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
    text(M,807,'Adelic ATG   /   A Bekenstein bound on the arithmetic null line','Sans',8.1,grey)
    text(R,807,'Baseline   '+revision[:7],'Mono',8.1,grey,'right')
    c.linkURL('https://github.com/johnjanik/Adelic_ATG/tree/'+revision,(R-104,H-812,R,H-797),relative=0)
    c.showPage()
bek='https://doi.org/10.1103/PhysRevD.23.287'
casini='https://arxiv.org/abs/0804.2182'
longoxu='https://arxiv.org/abs/1802.07184'
mtw='https://arxiv.org/abs/2107.00039'

begin(1,'What can be calculated today?','A Bekenstein bound on the null line',
      'A local information experiment now has a length, a conjugate energy and an absolute numerical coefficient. Applying it to a physical object requires a separate identification.')
note('Answer for the selected arithmetic limit',
     'Put an encoded message between two cuts and give the receiver access to the interval alone. If each signal agrees with the vacuum on the two exterior half-lines, accessible information obeys the following bound under the domain assumptions on page 2.')
equation(r'I_{\rm read}\ \leq\ \frac{2\pi}{\ln 2}\,R\,\overline{E}_+\ =\ 9.06472028\ldots\,R\,\overline{E}_+\quad{\rm bits}.',17)
p('Here <i>R</i> is half the separation in one null coordinate. The mean energy is the expectation of the positive generator translating that coordinate. Their product is invariant under a common change of affine units. No input from a black hole or from a fit to the Dirac spectrum occurs in the proof.')
heading('Three quantities that must be kept distinct')
table([('Quantity','Meaning','What is known'),
       ('Local information','Bits a receiver can decode','Bounded above on pages 2-3'),
       ('Relative entropy','Distinction from the vacuum','Calculated for pulses on pages 4-7'),
       ('Thermal entropy','Entropy of a complete system','Physical dictionary still needed')],
      [119,165,U-284],right=[],row=24)
p('Bekenstein’s usual expression for an isolated, weakly self-gravitating system uses the physical total energy and circumscribing radius. In bits it reads')
equation(r'\frac{S}{k_{\rm B}\ln 2}\ \leq\ \frac{2\pi}{\ln 2}\,\frac{E_{\rm tot}R_{\rm phys}}{\hbar c}.',17)
p('The matching numerical factor is significant because the modular dilation law fixes it. The two statements concern different observables. A tighter bound holds for coherent messages and the current algebra on page 4.')
note('Scope of the calculation',
     'This is an application of established modular and information inequalities in one realized ATG sector. The original arithmetic state has a recurrent clock. Passage to the continuous fluctuation representation and its marked translations is essential.',True)
end([('Bekenstein (1981)',bek),('Casini on relative entropy',casini),('Longo and Xu',longoxu),('Original comparison, p. 1',note_link('bekenstein',1))])


begin(2,'Two cuts    /    Proof','Where the factor of two enters',
      'The length in the modular identity is the full separation. The half-length in the information bound follows by testing the same state on both sides.')
p('In the selected continuous limit let <i>M</i><sub>c</sub> be the right half-line algebra after cut <i>c</i>. The vacuum is Ω. A prime denotes the commutant. For <i>a</i> &lt; <i>b</i>, the interval algebra lies inside both the right half-line at <i>a</i> and the left half-line at <i>b</i>.')
equation(r'{\cal A}=M_a\cap M_b^\prime,\qquad 2R=b-a,\qquad K_c=-\log\Delta_{\Omega,M_c}.',15)
bar(M,y+7,U,21,faint)
bar(M+U/4,y+7,U/2,21,pale)
for u,name in [(1/8,'Left exterior'),(1/2,'Local receiver'),(7/8,'Right exterior')]:
    text(M+U*u,y+21,name,'SB',9,teal if u==1/2 else grey,'center')
for u,name in [(.25,'a'),(.75,'b')]:
    segment(M+U*u,y+3,M+U*u,y+31,ink,1.1)
    text(M+U*u,y+43,name,'SerI',12,ink,'center')
y+=49
p('The modular flow at the first cut moves the other one to <i>a</i> + exp(−2π<i>t</i>)(<i>b</i> − <i>a</i>). Its generator and the generator at the other cut satisfy the first identity below. The second is the relative modular identity for a vector Ψ, where <i>D</i> denotes relative entropy against Ω on the indicated algebra, in nats.')
equation(r'K_a-K_b=2\pi(b-a)P_+,\qquad \langle K_c\rangle_\Psi=D_c-D_c^\prime.',15.8)
p('Use cyclic separating signal vectors at both cuts with finite indicated entropies and the common logarithmic domains for these identities, as in the trace study, p. 11. Smooth local Weyl pulses are covered directly. Write <i>E</i><sub>+</sub> for the mean of <i>P</i><sub>+</sub> in Ψ.')
heading('Compare the two containing regions')
p('Monotonicity of relative entropy bounds the interval value by each containing value. Rearranging the modular identities gives')
equation(r'2D_{\cal A}\ \leq\ D_a+D_b^\prime=4\pi R E_+ + D_a^\prime+D_b.',17)
p('If both exterior restrictions are vacuum, the last two terms vanish. A unitary acting inside the interval has this property since it commutes with each exterior. The result extends by convexity to mixtures of the specified localized vectors.')
note('Localization is testable',
     'Without exact exterior agreement the correction is half the sum of the two exterior relative entropies. Replacing either exterior by a list of unchanged position probabilities alone would leave its quantum relative entropy uncontrolled.')
p('For cylinder-dependent nested cuts the same argument replaces <i>R E</i><sub>+</sub> by the expectation of the second quantization of <i>R</i>(<i>z</i>)<i>p</i>, where <i>p</i> is null momentum and <i>z</i> the arithmetic residue channel. The weighted identity uses the corresponding domains.')
end([('Foundations 38, pp. 11-14',note_link('emergence',11)),('Two-cut identity, p. 11',note_link('trace-test',11)),('Cylinder cuts, p. 2',note_link('modular-response',2))])


begin(3,'Operational meaning    /    A fixed receiver','From relative entropy to readable bits',
      'A relative entropy in bits need not equal the number of bits learned. An ensemble and a common measurement turn the modular inequality into a communication bound.')
p('Let the classical label <i>X</i> have finite probability law <i>p</i><sub>i</sub>. Prepare a localized signal ω<sub>i</sub> obeying page 2 and let ρ be their average. Restrict every state to the same interval algebra. Denote the vacuum state there by ω. In nats the ensemble chain rule gives')
equation(r'\sum_i p_i D(\omega_i\Vert\omega)=\chi_{\cal A}+D(\rho\Vert\omega),\qquad'
         r'\chi_{\cal A}=\sum_i p_i D(\omega_i\Vert\rho).',14.6)
p('This is Donald’s identity, valid also for normal states and finite ensembles with finite costs. Relative entropy decreases under the receiver’s measurement. The output law gives a classical mutual information in bits. Consequently')
equation(r'I(X;Y)\ln2\ \leq\ \chi_{\cal A}\ \leq\ 2\pi R\,\overline{E}_+-D(\rho\Vert\omega).',16)
p('The residual term measures how well the average signal itself can be distinguished from vacuum. It is part of the energy budget even when it carries no label information. This avoids separate divergent von Neumann entropies of local field states.')
heading('A test for a proposed arithmetic code')
p('For <i>M</i> equiprobable messages and decoding error ε, Fano’s inequality yields a necessary condition. Here <i>h</i><sub>2</sub> is binary entropy in bits.')
equation(r'\log_2 M-h_2(\epsilon)-\epsilon\log_2(M-1)'
         r'\ \leq\ (2\pi/\ln2)\,R\,\overline{E}_+ .',15)
p('For 0.94 bits of information the required product is at least 0.10369. To apply this test to the persistent pointer study we would need a common localized encoding of its records and clocks, a fixed receiver, and the mean null energy of that encoding.')
note('Why the comparison price cannot replace energy',
     'One shared amplitude bit is a price for preparing a controller tensor under asymptotic comparison. The null energy on page 2 prices a state. In particular a clock that depends on the unknown label cannot be an uncharged extra channel for that label in the measurement inequality.',True)
p('On the original finite corner with normalized trace τ and faithful density <i>d</i>, the related identity for finite terms contains no radius. With <i>S</i><sub>τ</sub>(ρ) = −τ(ρ log ρ),')
equation(r'S_\tau(\rho)-S_\tau(d)=\tau[(\rho-d)(-\log d)]-D(\rho\Vert d).',14.5)
end([('Finite corner, p. 3',note_link('trace-test',3)),('Sign mixtures, pp. 4-5',note_link('modular-response',4)),('Pointer cost, p. 18',note_link('amplification',18))])


begin(4,'Coherent pulses    /    A stronger estimate','What the current itself can carry',
      'Restrict the message states to smooth local coherent displacements and the receiver to the interval current algebra. The exact modular weight is then a parabola.')
p('In one channel take real smooth <i>f</i> compactly supported in (<i>a</i>, <i>b</i>). Write <i>N</i> for the algebra generated by the interval Weyl operators, contained in the intersection on page 2. The vacuum is Ω. The momentum variable is positive, with measure d<i>p</i>/<i>p</i>. In our convention')
equation(r'\xi_f(p)=ip\int e^{ipv}f(v)\,dv,\qquad \Psi=W(\xi_f)\Omega,\qquad dE_+(v)=\pi |f^\prime(v)|^2\,dv.',14.4)
p('Introduce the increasing fractional linear coordinate <i>u</i> = (<i>v</i> − <i>a</i>)/(<i>b</i> − <i>v</i>). Carry <i>f</i> into the positive half-line by setting <i>h</i>(<i>u</i>) = <i>f</i>(<i>v</i>), extended by zero. This change of test functions preserves both parts of the one-particle inner product.')
equation(r'2\Vert\xi_f\Vert^2=\int_{\mathbf{R}^2}\frac{|f(v)-f(w)|^2}{(v-w)^2}\,dv\,dw,'
         r'\qquad {\rm Im}\langle\xi_f,\xi_g\rangle=\pi\int f\,g^\prime\,dv.',14)
p('The first identity follows by Parseval and the second by reality and integration by parts. The fractional transformation preserves the two-point integration kernel on the extended line. The derivative integral is invariant by substitution. Polarization and density of the complex spans on both intervals give a unitary. Second quantization carries the vacuum and the test algebra to their half-line counterparts.')
p('The positive half-line test algebra is the half-line factor used in the previous calculation. It is dilation invariant and cyclic on the vacuum. The vacuum-preserving conditional expectation onto it therefore acts on a dense subspace as the identity. This is the argument on page 13 of the modular response study.')
heading('Pull back the known half-line formula')
equation(r'D_N(\Psi\Vert\Omega)=2\pi^2\int_0^\infty u|h^\prime(u)|^2\,du'
         r'=2\pi\int_a^b\frac{(v-a)(b-v)}{b-a}\,dE_+(v).',15.2)
p('The weight is at most (<i>b</i> − <i>a</i>)/4 = <i>R</i>/2. The energy density here is nonnegative. For several arithmetic channels, integrate the same identity against their normalized measure. The ensemble argument of page 3 now gives')
equation(r'D_N\leq\pi R E_+,\qquad I_{\rm read}\,\ln2\leq\chi_N\leq\pi R\,\overline{E}_+.',16)
note('Why the ceiling changed',
     'The exact current computation uses both endpoints simultaneously. The broader two-cut proof uses monotonicity separately at each end. We need no claim of equality between the current test algebra and the entire interval intersection.')
end([('Current test functions, pp. 12-13',note_link('emergence',12)),('Normalization, p. 13',note_link('modular-response',13)),('Morinelli, Tanimoto and Wegener',mtw)])


begin(5,'Examples    /    Where the energy lies','Two pulses of identical energy',
      'Place both pulses in (0, 1) with unit null energy and symmetric profiles. Either half-line gives π nats. The interval can distinguish their different energy distributions.')
def weights():
    global y
    left=M+33
    right=R-13
    def xx(v): return left+(right-left)*v
    def yy(w): return y+136-104*w
    for v in [0,.25,.5,.75,1.]:
        segment(left,yy(v),right,yy(v))
        text(left-8,yy(v)+3,f'{v:g}','Sans',8,grey,'right')
        text(xx(v),yy(0)+14,f'{v:g}','Sans',8,grey,'center')
    for i,(name,col,func) in enumerate([
            ('Left cut',grey,lambda x:x),('Right cut',orange,lambda x:1-x),
            ('Interval',teal,lambda x:x*(1-x))]):
        offset=left+i*135
        segment(offset,y+10,offset+21,y+10,col,2.3)
        text(offset+28,y+13,name,'SB',9,col)
        curve=c.beginPath()
        for j in range(101):
            v=j/100
            (curve.moveTo if j==0 else curve.lineTo)(xx(v),H-yy(func(v)))
        c.setLineWidth(2.5 if i==2 else 1.4)
        c.setStrokeColor(HexColor(col))
        c.drawPath(curve)
    text((left+right)/2,y+168,'Position v along the null interval','SB',8.4,grey,'center')
    y+=180

weights()
p('The vertical axis is the weight multiplying each element of null energy before the common factor 2π. The interval weight vanishes at both ends. The first pulse is the example used in the modular response study. Both profiles vanish outside the unit interval.')
equation(r'f_1(v)=\sqrt{\frac{8}{5\pi^3}}\sin^4(\pi v),\qquad'
         r'f_2(v)=\sqrt{\frac{105}{2\pi}}\,v^2(1-v)^2.',15.5)
table([('Profile','Exact interval cost','Nats','Bits of relative entropy'),
       ('Sine','π/3 + 133/(144π)','1.341192','1.934931'),
       ('Polynomial','π/3','1.047198','1.510787')],
      [104,138,75,U-317],right=[2,3],row=23)
p('For the sine profile the energy density has constant term one and cosine coefficients (−4, −4, 4, −1)/5 at frequencies 2π<i>j</i> for <i>j</i> from 1 to 4. Integration against <i>v</i>(1 − <i>v</i>) gives the table. The polynomial density is 210<i>v</i><super>2</super>(1 − <i>v</i>)<super>2</super>(1 − 2<i>v</i>)<super>2</super>. These finite-smoothness examples have at least quadratic endpoint zeros. After the coordinate change, <i>h</i> and <i>u h</i>′ are of order <i>u</i><super>2</super> at zero and <i>u</i><super>−2</super> at infinity or smaller. Smooth cutoffs approximate both in the first Sobolev norm and hence the one-particle norm. This gives convergence in the dilation generator domain and of its coherent expectations, which equal the half-line relative entropies.')
heading('Is the stronger coefficient sharp?')
p('Normalize [<i>v</i>(1 − <i>v</i>)]<super>m</super> to unit energy. Beta integration gives the ratio <i>D</i><sub>N</sub>/(π<i>R E</i><sub>+</sub>) = 2(2<i>m</i> − 1)/(4<i>m</i> + 1), approaching one. Smooth compact approximants give the same supremum. For each fixed smooth profile, equally likely opposite weak displacements also approach its ratio for Holevo information by the sign-mixture theorem applied after the coordinate change. This does not prove equality for a single measurement.')
end([('Original pulse, p. 3',note_link('modular-response',3)),('Weak mixtures, pp. 4-5',note_link('modular-response',4)),('Half-line localization, p. 12',note_link('emergence',12))])


begin(6,'The arithmetic calculation    /    Original arrows','Return to rational dilations',
      'The interval value π/3 can be computed as a limit of costs on the original replicated arithmetic states. The calculation uses a specific encoding of the polynomial pulse.')
p('Work in the finite corner with trace τ, arithmetic state ψ and density <i>d</i> proportional to the inverse real coordinate. The compressed rational dilation <i>w</i><sub>q</sub> has modular frequency −log <i>q</i> and source mass μ<sub>q</sub> = ψ(<i>w</i><sub>q</sub>*<i>w</i><sub>q</sub>). Let <i>q</i> = <i>r</i>/<i>s</i> run through the <i>m</i><sub>L</sub> reduced fractions with 1 ≤ <i>s</i> &lt; <i>r</i> ≤ <i>L</i>. Put <i>k</i> = log <i>q</i> / (2π).')
equation(r'c_q=\sqrt{\frac{q}{2\pi m_L\mu_q}}F(k),\qquad'
         r' B_L=\sum_q(c_qw_q+\overline{c_q}w_q^*),\qquad U_n=e^{iB_L/\sqrt{n}}.',15.5)
p('The trace study, pp. 5-8, gives the following expansion for <i>n</i> independent copies. For fixed height the error vanishes as <i>n</i> grows. It also vanishes along the schedule <i>L</i> = max(2, floor(√log <i>n</i>)) for bounded <i>F</i>. Matching labels survive the double commutator because the arrows are orthogonal.')
equation(r'D\left((U_ndU_n^*)^{\otimes n}\Vert d^{\otimes n}\right)'
         r'=\sum_q\mu_q|c_q|^2(\log q)(1-q^{-1})+o(1).',15.8)
heading('Choose the interval profile before taking the limit')
p('For the polynomial on page 5 set <i>A</i> = √(105/(2π)). The transformed test is <i>h</i>(<i>u</i>) = <i>A u</i><super>2</super>/(1 + <i>u</i>)<super>4</super>. Using the Mellin convention of the trace study and Euler’s beta function gives')
equation(r'G(k)=\int_0^\infty u^{ik}h(u)\,\frac{du}{u}'
         r'=A\,{\rm B}(2+ik,2-ik)=\frac{A(1+k^2)\pi k}{6\sinh(\pi k)},',15.9)
equation(r'F(k)=-\frac{e^{\pi k/2}\Gamma(1-ik)}{\sqrt{2\pi}}G(k),\qquad'
         r'(1-e^{-2\pi k})|F(k)|^2=k|G(k)|^2.',15.5)
p('Here <i>F</i> is the normalized Fourier transform of the one-particle wave in log momentum with kernel exp(−<i>ik</i> log <i>p</i>). The gamma identity and its continuous limit at zero give the second line. Thus the replicated cost has the following explicit leading term.')
equation(r'C_L=\frac{1}{m_L}\sum_q q k^2 |G(k)|^2'
         r'=\frac{35\pi}{6m_L}\sum_q\frac{k^4(1+k^2)^2}{(1-q^{-1})^2}.',16.8)
note('What the sum prices',
     'It prices the full state for the transformed half-line test. Equality of the limit with the interval value follows from the explicit profile and the unitary on page 4. It does not require continuity of relative entropy under arbitrary scaling limits.')
end([('Arithmetic state, p. 3',note_link('trace-test',3)),('Replica expansion, p. 5',note_link('trace-test',5)),('Mellin conventions, p. 8',note_link('trace-test',8))])


begin(7,'The arithmetic calculation    /    Limit and checks','How slowly the sum converges',
      'At height 4096, the five million reduced fractions still miss over one fifth of the limiting value. The table gives the leading replica cost at each fixed height.')
with open('arrows.csv',encoding='utf8') as f:
    rows=list(csv.DictReader(f))
show=[('Height L','Primitive labels','Cost in nats','Share of limit')]
for r in rows:
    if int(r['height']) in (16,64,256,1024,2048,4096):
        show.append((r['height'],f"{int(r['primitive_labels']):,}",
                     f"{float(r['coefficient_nats']):.6f}",f"{float(r['fraction_of_limit']):.2%}"))
table(show,[100,134,130,U-364],row=23)
heading('The limit follows from primitive counting')
p('Write <i>x</i> = <i>s</i>/<i>r</i> and let <i>H</i>(<i>x</i>) be the summand including 35π/6 on page 6. It decreases with <i>x</i>. Indeed <i>k</i><super>2</super>/(1 − exp(−2π<i>k</i>)) increases with <i>k</i> by exp(<i>t</i>) − 1 ≥ <i>t</i>. Near zero <i>H</i>(<i>x</i>) grows at most like 1 + |log <i>x</i>|<super>8</super>. Its integral is')
equation(r'J=\int_0^1 H(x)\,dx=2\pi\int_0^\infty k^2 |G(k)|^2\,dk'
         r'=2\pi^2\int_0^\infty u |h^\prime(u)|^2\,du=\pi/3.',15.2)
p('The substitution <i>x</i> = exp(−2π<i>k</i>) cancels the factor <i>q</i>. Parseval on the logarithmic coordinate gives the third expression. The last follows by the interval substitution. Before imposing coprimality, monotonicity gives a row error bound')
equation(r'0\leq rJ-\sum_{s=1}^{r-1}H(s/r)\leq r\int_0^{1/r}H(x)\,dx'
         r'=O(1+\log^8 r).',15.5)
p('Replace <i>rJ</i> by (<i>r</i> − 1)<i>J</i> at constant extra cost per row. Apply Möbius inversion to these differences, summing over common divisors <i>d</i> up to <i>L</i>. Each divisor contributes at most order (<i>L</i>/<i>d</i>)(1 + log<super>8</super>(<i>L</i>/<i>d</i>)). Since <i>m</i><sub>L</sub> is asymptotic to 3<i>L</i><super>2</super>/π<super>2</super>, we obtain')
equation(r'C_L=\pi/3+O\left((1+\log^9 L)/L\right).',16)
p('The asymptotic estimate proves convergence. Its constants give no useful accuracy guarantee at the displayed heights. The independent frequency integral agrees with π/3 to ten displayed decimal places.')
end([('Primitive counting, p. 7',note_link('trace-test',7)),('Arithmetic limit, p. 6',note_link('emergence',6)),('Original entropy comparison',note_link('bekenstein',2))])


begin(8,'Interpretation    /    The original question','From a null interval to a physical body',
      'The coefficient 2π is fixed by the modular action. What remains is to identify the object whose size, energy and information are being compared.')
heading('A physical test that needs no Newton constant')
p('A common rescaling of the null length and inverse rescaling of its translation generator cancels out. The unresolved issue is how a physical body and its dynamics map into this net. For a physical memory we would need one localized experiment including any side information. A sufficient comparison would be')
equation(r'R\,\overline{E}_+\ \leq\ \frac{R_{\rm phys}\,\overline{E}_{\rm tot}}{\hbar c}.',17)
p('A spatial radius, rest frame and total Hamiltonian still require a bulk reconstruction. The null data admit different opposite translations. Even a physical bound on readable messages would need an entropy argument before it applied to all thermodynamic states. Newton’s constant is unnecessary for the ordinary energy-radius bound.')
heading('What the original spectral count would require')
p('At level <i>k</i> the maximal one-flip alphabet has log<sub>2</sub> size 2<i>k</i> − log<sub>2</sub>(2<i>k</i>) + <i>o</i>(1). Suppose a local code reads that alphabet with vanishing error and uses mean null energy at most <i>u</i> times the positive Dirac level, with <i>u</i> a fixed conversion into inverse null length. Page 3 then forces')
equation(r'E_{k+1}=\frac{1}{2}+t(\sqrt{k+1}-1),\qquad'
         r'\liminf_{k\to\infty}\frac{R_k u}{\sqrt{k}}\geq\frac{\ln 2}{\pi t}.',16.6)
p('For <i>t</i> = 2<super>−20</super> the lower coefficient is about 231,353. This tests any proposed encoding. A fixed-radius realization with that energy law would fail. The labels have yet to be realized as such messages.')
heading('Why the black-hole calculation remains separate')
p('Substituting the Schwarzschild radius 2<i>G E</i>/<i>c</i><super>4</super> into the physical expression gives the familiar quadratic value algebraically. The independent area law supplies its physical meaning at a horizon, outside the weak-gravity argument.')
equation(r'I_{\rm BH}=\frac{A}{4\ell_{\rm P}^{\,2}\ln2}=\frac{4\pi}{\ln2}'
         r'\left(\frac{E}{E_{\rm P}}\right)^2\quad{\rm (Schwarzschild)}.',16.6)
note('Verdict',
     'Matching the one-flip count of 2<super>41</super> bits per squared ATG unit to 18.12944 bits per squared Planck energy takes a fitted unit of about 348,275 Planck energies. The null bound leaves the conversion, the area and the one-quarter law undetermined.',True)
end([('Spectral count, p. 2',note_link('bekenstein',2)),('Other translations, pp. 8-9',note_link('modular-response',8)),('Bekenstein (1981)',bek)])

c.save()
with fitz.open(tmp/'body.pdf') as pdf:
    for pg,rect,data in formulas:
        with fitz.open(stream=data,filetype='pdf') as src:
            pdf[pg].show_pdf_page(rect,src,0)
    pdf.save('null-bound.pdf',garbage=4,deflate=True,use_objstms=1)
with fitz.open('null-bound.pdf') as pdf:
    for pg in pdf:
        assert len(pg.get_links())>=3 and '\ufffd' not in pg.get_text()
scratch.cleanup()
