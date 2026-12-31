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
    text(R,36,'COMMON ORIGIN   /   %02d  OF  19'%i,'SB',8.1,grey,'right')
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
       ('Can one dilation fix physical time?','A compact pulse with unbounded tails','13-15'),
       ('Can another receiver read the bit?','A sharp leading cost at fixed contrast','16-19')],
      [202,244,U-446],right=[2],row=22)
p('In the last test even a different receiver reading the same bit must pay a growing arithmetic cost. These are free-field comparisons of identifiability. They do not posit a microscopic gravitational law.')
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


begin(4,'Generation    /    How far can joint operations reach?','Almost every joint orbit is finite',
      'Small coefficients are irrelevant to this statement. It concerns which rational arrows are possible on a given triple. Arbitrarily many such triples can be present.')
p('At a triple of positions <i>z</i> write <i>F</i>(<i>z</i>) for the set of positive rational multipliers that carry the triple back into the three windows, including the identity. A reduced multiplier <i>a</i>/<i>b</i> must satisfy')
equation(r'b\mid y_1,\qquad b\mid y_2,\qquad a\leq b/\max(x_1,x_2).',16)
p('Condition on the three real coordinates. Outside finitely many primes, the probability that a prime <i>r</i> divides both forward records is 1/<i>r</i>². The sum converges. Almost surely the common divisor has finitely many prime factors and finite valuations. This bounds the possible denominators and then the numerators. Arbitrary products of the joint steps remain in this orbit.')
heading('From the arithmetic state to matrix blocks')
p('In the cyclic Hilbert space of ρ use the usual crossed product coordinates. Vectors have a source triple and a rational arrow triple to an allowed endpoint. The squared norm integrates the sum of the squared arrow coefficients against the source measure. An original position acts by its value at the endpoint. A left joint step changes that endpoint while fixing the source.')
p('For each source split the countable list of arrows into connected components under the joint steps. The preceding finiteness holds also at endpoints, since rational multiplication is nonsingular and the list is countable. Order each component by the first rational coordinate and normalize its smallest positive multiplier to one. In that basis')
equation(r'(J_q)_{rs}=1_{\{r=qs\}},\qquad G_{rs}=\lambda_{\max(r/s,s/r)}\quad(r\ne s),'
         r'\qquad G_{rr}=0.',15.2)
p('Thus every pair of distinct sites in one component is directly connected. The component shapes are countable. The two signs on page 3 are constant on each component. Splitting a shape by these signs leaves its matrix entries unchanged.')
note('Operations covered by this decomposition',
     'All joint arrows, the original diagonal positions and the state modular unitaries act within these blocks. Modular phases are diagonal in arrow coordinates. Products and weak limits still act within the blocks. Taking an independent slice of a tensor factor is a different operation. It can move an endpoint to a new component.')
end([('Joint orbit calculation',contact(13)),('Arithmetic representation',note_link('modular',3)),('Slicing the coupling',detect(11))])


begin(5,'Obstruction    /    One transverse Lorentz transformation','A finite matrix cannot shift momentum',
      'A second half-sided inclusion on an abstract Hilbert space need not describe a new spatial axis. We test a transverse inclusion compatible with the original null momentum in a relativistic spacetime.')
p('In units with <i>c</i> = <font name="Math">ℏ</font> = 1 let <i>P</i><sub>+</sub> = <i>p</i> &gt; 0 act on one particle with measure d<i>p</i>/<i>p</i>. A null rotation <i>U</i>(<i>s</i>) fixing this generator shears a transverse momentum <i>K</i>. It commutes with <i>P</i><sub>+</sub>, as does <i>V</i>(<i>t</i>) = exp(<i>itK</i>). The required relation is')
equation(r'U(s)^* V(t)U(s)=e^{istP_+}V(t).',17.5)
heading('Test the operators generated by the joint exchange')
p('Give each component of page 4 even the full algebra on the longitudinal variable, including its modular dilation, and all matrices on the component. Do not add maps between the components. Any two candidate groups in this enlarged algebra commuting with <i>p</i> must act as matrices at almost every <i>p</i> and component. At a matrix size <i>n</i>, taking determinants forces')
equation(r'e^{instp}=1.',17)
p('Already <i>s</i> = <i>t</i> = 1 fails outside a countable set of momenta. Thus the generated one-particle motions cannot contain these transverse transformations. This includes the homogeneous exchange and arbitrary functional calculus inside this algebra. On finite matrices the generator error in operator norm is at least |<i>sp</i>|, by taking the normalized trace of the difference.')
heading('A finite factor version')
p('The same obstruction holds in any finite von Neumann algebra at fixed <i>p</i>. A faithful normal tracial state gives τ(<i>V</i>(<i>t</i>)) = exp(<i>istp</i>) τ(<i>V</i>(<i>t</i>)). This contradicts continuity at zero. For measurable fibres one may use a countable set of times and the decomposed self-adjoint generator.')
p('For example, suppose all independent left actions of the full finite matter factor in its standard Hilbert space must commute with these spatial groups. The groups then belong to its finite right commutant at fixed <i>p</i>. This stronger internal symmetry requirement would also obstruct the shear.')
note('Limit of the argument',
     'The theorem tests an exact one-particle realization, with the specified operations. Infinite multiplicities that the dynamics can move, new scaling limits or interacting boosts mixing particle numbers need a separate test. We have not excluded those mechanisms.',True)
end([('Null rotation law',note_link('ward',13)),('Earlier spectral test',pair(8)),('Current model',contact(9)),('Finite factor',detect(20))])


begin(6,'A different action    /    The primitive residue channels','What the independently marked steps fix',
      'The primitive numerator and denominator of one arrow carry different data from the three position records of the interaction. There is an exact rigidity result on this second space.')
p('With the arm decomposition and reference clocks, modular frequency extraction and normal slices isolate each target arrow up to scalar. Retaining the actual marks, compressed left multiplication and polar decomposition give the shift of the normalized arrow label by a prime <i>r</i>. The reduced pair lives on the primitive residue space with normalized conditional Haar law ν.')
equation(r'X=\prod_r (\mathbb{Z}_r^2\setminus r\mathbb{Z}_r^2),\qquad'
         r'T_r(a,b)=(ra,b)\ {\rm if}\ r\nmid b,\quad (a,b/r)\ {\rm otherwise}.',15.2)
p('The maps act on all coordinates, including unit digits at other primes. The full shift also moves logarithmic frequency and sometimes changes height. Using the residue map alone at fixed frequency is an extra choice. It is not the original joint step.')
heading('A conditional positive result')
p('Consider a possible transverse offset <i>d</i>(<i>z</i>) for each primitive label. If every reduced prime step must leave it fixed, it is constant almost everywhere. Indeed the earlier mixing theorem says the common invariant functions of the <i>T</i><sub>r</sub> in <i>L</i>²(<i>X</i>,ν) are constants. Apply it to the bounded arctangent of each component of <i>d</i>.')
p('For clarity, the theorem uses the independent valuation differences and the two sets of unit digits. Prime steps shift the valuation differences. A nontrivial unit character picks up nontrivial phases on primes with divergent reciprocal sum, so an invariant coefficient has zero pairing with every cylinder. The remaining coefficient is a tail function of independent valuations.')
heading('Why this does not construct a transverse direction')
p('Suppose both all cylinder projections and all normalized prime transports act as internal labels commuting with the putative transverse groups. In one copy of <i>L</i>²(<i>X</i>,ν) the commutant of the cylinders consists of multipliers. Commuting also with the prime transports makes each multiplier invariant, hence scalar. This leaves no room for the relation on page 5 at fixed <i>p</i>.')
note('Exact invariance is also sensitive to resolution',
     'At any height cutoff choose a finite set of larger primes. The event that at least one divides the numerator is invariant under every retained step. Its measure is 1 minus the product of <i>r</i>/(<i>r</i> + 1) over the set. One can make this arbitrarily close to one half using divergence of the prime reciprocal sum and sufficiently large starting primes.')
end([('Target extraction',detect(11)),('Polar shifts',note_link('marking',3)),('Residue action',mix(5)),('Ergodicity proof',mix(7))])


begin(7,'Existence by comparison    /    A field realization','Allow the exchange to act at each point',
      'We now grant a physical spacetime and give the interaction a particularly strong locality property. Even with this advantage, its matrix entries leave some relative positions free.')
heading('An explicit additional choice')
p('Collect the identical matrix blocks of page 4 by shape and by third sign. The resulting one-particle channel space is a direct sum of finite site spaces with infinite multiplicities. For each nonzero class the multiplicity contains a diffuse source measure, because the sources have continuous real coordinates and the arrows are countable. It is real separable and infinite dimensional.')
equation(r'{\cal K}_\rho\simeq\bigoplus_\alpha\mathbb{C}^{n_\alpha}\otimes{\cal L}_\alpha,'
         r'\qquad \pi_\rho(G)=\bigoplus_\alpha G_\alpha\otimes 1.',16)
p('Identify each multiplicity by a real unitary with functions on a transverse plane. Give each site an independent neutral scalar field of the same positive mass <i>m</i>. In momentum coordinates let <i>p</i> generate translations of <i>u</i> = <i>t</i> + <i>x</i> and <i>q</i> those of <i>v</i> = <i>t</i> − <i>x</i>. The free mass shell reads')
equation(r'q=\frac{m^2+|\mathbf{k}|^2}{4p},\qquad H=p+q,\qquad P_x=p-q,\qquad'
         r'd\mu\ \propto\ (dp/p)\,d^2\mathbf{k}.',15.8)
p('The scalar wedge theorem gives the original longitudinal vacuum dilation and real structure in transverse position. Their Tomita operator fixes the original real standard subspace. The original wedge and all first null translates are therefore unchanged. Rotating the scalar construction to the transverse axis gives the corresponding wedge and proper standard half-sided inclusions there. In those coordinates the one-ray current proof of interval cyclicity applies again.')
heading('What locality has been granted')
p('Every joint matrix is independent of the transverse coordinates. It acts at a point on the field labels. For a real orthogonal evolution one may exponentiate the real skew matrix with entries from the frequency derivative of the exchange, proportional to λ<sub>q</sub> log <i>q</i> times (<i>J</i><sub>q</sub> − <i>J</i><sub>q</sub>*). The sum converges by the height bound. Equivalently a real doublet can implement the complex pulse by its cosine and sine blocks.')
note('Where the extra geometry entered',
     'Transverse motion acts on the multiplicities that the joint matrices leave untouched. Their identification with a plane and the mass shell were supplied for this comparison. Neither follows from the exchange.',True)
end([('Scalar wedge theorem',bw),('Wedge identification',pair(9)),('Interval cyclicity',em(12)),('Height bound',detect(10))])


begin(8,'A quantitative test    /    What one interaction can align','The clock measures a relative shift',
      'Fix one finite component. Assign a tentative displacement to each field in the same transverse direction. We can compute exactly which displacements keep the exchange internal.')
p('Write <i>D</i> = diag(<i>d</i><sub>i</sub>). In the chart shifted by <i>d</i><sub>i</sub> on species <i>i</i>, pull the vacuum modular generator of the right transverse wedge back to the original Hilbert space. If <i>K</i><sub>y</sub> denotes minus the logarithm of its modular operator, the one-particle identity on the common smooth domain is')
equation(r'K_y(D)=K_y(0)+2\pi D H,\qquad'
         r'\frac{1}{2\pi}[K_y(D),G]H^{-1}=[D,G].',16.8)
p('Indeed pullback moves each wedge edge backwards. A parallel forward motion by distance <i>d</i> subtracts 2π<i>dH</i>. The unshifted clock and energy commute with the site matrix. The positive mass ensures the inverse is bounded. The normalized commutator extends to a matrix on the site space.')
heading('A test with no cancellation between edges')
equation(r'\frac{1}{2}\Vert[D,G]\Vert_{\rm HS}^2=\sum_{i<j}|G_{ij}|^2(d_i-d_j)^2.',17.5)
p('These are the edge weights of a graph Laplacian. If the smallest positive eigenvalue on a connected component is γ, the sum of squared deviations from its ordinary mean is bounded by the displayed quantity divided by γ. This is a finite-component estimate. A common positive lower bound on γ across all components is unnecessary for exact equality.')
def two_pairs():
    global y
    bar(M,y,U,132,faint)
    for j,(name,desc,shade) in enumerate([('Move whole pairs','clock defect 0',teal),
                                            ('Move one end of each pair','clock defect 0.044908',orange)]):
        x=M+U*(.25+.5*j)
        text(x,y+20,name,'SB',9.2,shade,'center')
        for i,tag in enumerate(['+','-']):
            t=y+50+30*i
            text(x-92,t+4,tag,'SB',11,ink)
            segment(x-59,t,x+59,t,grey,1)
            for k in (0,1):
                u=x+(2*k-1)*59
                c.setFillColor(HexColor(shade))
                c.circle(u,H-t,10.5,stroke=0,fill=1)
                text(u,t+3,str(8*(k if j else i)),'SB',9,'#FFFFFF','center')
        text(x,y+115,desc,'SB',9.1,shade,'center')
    segment(M+U/2,y+14,M+U/2,y+118,line)
    y+=142
two_pairs()
p('Each line is an active 3/2 pair of a different third sign. Numbers in the circles are offsets. Here the defect is the operator norm of the normalized commutator. It equals λ<sub>3/2</sub> times the largest within-pair difference. At separation eight the two configurations are readily distinguished by the test.')
p('The offsets are relative. Shifting all sites in a component by the same amount leaves every edge difference unchanged. The test uses a transverse clock as input.')
end([('Clock displacement',pair(13)),('Active pairs',contact(18)),('Trace weights',contact(14))])


begin(9,'Residual freedom    /    Common placement is underdetermined','An active sector can still move sideways',
      'Translate every site of the negative third sign by the same transverse distance. This keeps every joint transition pointwise. Moving one end alone would fail the preceding test.')
p('Compose the chart of page 7 with the partial translation by <i>l</i> ≥ 0 and pull back the scalar net. All spacetime translations, longitudinal wedges, joint site matrices and the vacuum remain fixed on the arithmetic space. The transverse wedge clocks change.')
heading('The size of one fixed preparation')
p('At one active site of each sign, exponentiate the field smeared with <i>F</i> to give a time-zero momentum impulse. Fix this vector in the initial chart. The unit-ball normalization gives')
equation(r'F(\mathbf{x})=\sqrt{\frac{3465}{128\pi}}\,(1-|\mathbf{x}|^2)_+^2,\qquad'
         r'E_j=\frac{1}{2}\int F^2\,d^3x=2.',16.4)
p('In the new chart the two balls are separated by <i>l</i>. An omitted open piece of either ball contains a conjugate momentum detector whose Weyl expectation acquires a nontrivial phase. The smallest radius is therefore attained in the limit by the midpoint enclosure. In natural units,')
equation(r'E=4,\qquad R_\parallel=1,\qquad R_{\rm ball}=1+\ell/2.',17)
p('Integrate the field displacement and <i>F</i> over the transverse plane. For positive time the resulting one-dimensional Klein-Gordon solution with initial velocity <i>f</i> is')
equation(r'\frac{1}{2}\int_{x-t}^{x+t} J_0\!\left(m\sqrt{t^2-(x-r)^2}\right) f(r)\,dr.',15.3)
p('This follows by differentiation and the Bessel equation. As <i>x</i> approaches 1 + <i>t</i> from below, the kernel tends uniformly to one on the overlap with the support of <i>f</i>. The integral is positive there. Reflection and odd time evolution give both fronts at ±(1 + |<i>t</i>|).',6)
heading('Even a fixed local apparatus leaves unused directions')
p('For a stricter test, keep the identity orbit of each source unshifted. It contains the cyclic vector ξ of ρ. The original interval contact uses only currents along ξ in each copy. A different coset of the joint shifts still contains active pairs. In the event on page 3 require in addition that 1/2 &lt; <i>x</i><sub>1</sub> &lt; 2/3 and 12 divides <i>y</i><sub>1</sub>. Halving record one lands in the third shell. Take that new triple as source. The original pair now lies in the coset of the arrow (2,1,1), disjoint from the identity orbit.')
p('Both signs still have positive measure. Shift just the negative components of this coset. This keeps the contact fixed and permits the two-impulse test on active matrices outside its current directions. Their preparation by that contact is unproved.')
end([('Impulse proof',pair(12)),('Active current directions',contact(9)),('Local apparatus',detect(20)),('Pair event',contact(18))])


begin(10,'Energy and length    /    One receiver for all components','Vary the cuts and keep the correlations',
      'The radius ambiguity leaves a different possibility open. Bound the information in the whole experiment using cuts fitted separately to its components.')
p('Suppose the Hilbert space and vacuum factor over finitely many groups of current directions. Each group has compatible positive null translations and a wedge family <i>M</i><sub>j</sub>(<i>u,v</i>) as in the paired study. A right wedge runs towards larger <i>u</i> and smaller <i>v</i>. Choose numbers <i>a</i><sub>j</sub> &lt; <i>b</i><sub>j</sub> and <i>c</i><sub>j</sub> &lt; <i>d</i><sub>j</sub>. Take the tensor products')
equation(r'L=\bigotimes_j M_j(a_j,d_j),\qquad N=\bigotimes_j M_j(b_j,c_j)\subset L,\qquad'
         r'{\cal A}=L\cap N^\prime.',15.5)
p('Write <i>R</i><sub>+,j</sub> = (<i>b</i><sub>j</sub> − <i>a</i><sub>j</sub>)/2 and <i>R</i><sub>−,j</sub> = (<i>d</i><sub>j</sub> − <i>c</i><sub>j</sub>)/2. The full vacuum modular logarithms add across the tensor factors. With <i>K</i> = −log Δ, the paired identity on the common smooth core gives')
equation(r'B=\frac{K_L-K_N}{4\pi}=\sum_j\left(R_{+,j}P_{+,j}+R_{-,j}P_{-,j}\right).',17.4)
heading('A joint relative entropy estimate')
p('Use a signal vector cyclic and separating at both wedges with finite indicated relative entropies and in the domains of the modular identities. Let <i>D</i><sub>F</sub> denote its relative entropy against vacuum on an algebra <i>F</i>. The full modular expectation on <i>L</i> is <i>D</i><sub>L</sub> − <i>D</i><sub>L′</sub>. Subtract the identity for <i>N</i> and apply monotonicity twice.')
equation(r'2D_{\cal A}\leq D_L+D_{N^\prime}=4\pi\langle B\rangle+D_{L^\prime}+D_N.',16.2)
p('For a finite ensemble let the bar denote the average over its preparations. Take any one measurement with effects in the joint algebra. Donald’s identity against vacuum and data processing for the measurement give')
equation(r'I(X;Y)\ln 2\leq\chi_{\cal A}\leq 2\pi\,\overline{\langle B\rangle}'
         r'+\frac{\overline{D_{L^\prime}+D_N}}{2}-D(\overline{\rho}_{\cal A}\Vert\omega_{\cal A}).',15.8)
note('The signals may be entangled',
     'Only the reference vacuum and the chosen wedge algebras were factored. Vacuum agreement on each joint exterior removes the positive correction. Separate agreement on its individual components would not suffice. The probability bound extends by limits of such preparations if the right side is controlled.')
end([('Paired clock formula',pair(4)),('Information proof',pair(5)),('Relative modular identity',note_link('trace-test',11)),('Longo and Xu',longoxu)])


begin(11,'An upper bound    /    What a physical interpretation must supply','Bounding the cost without measuring size',
      'Fix the ensemble and the receiver once. The best upper bound may be much smaller than the cost of forcing every channel to use the same two endpoints.')
p('Allow any specified collection of finite groupings and cut profiles for which the hypotheses on page 10 hold and the receiver belongs to the joint algebra. In natural units define a cost in modular units. Use infinity for an empty collection.')
equation(r'{\cal C}=\inf_{\rm profiles}\left\{\overline{\langle B\rangle}'
         r'+\frac{\overline{D_{L^\prime}+D_N}}{4\pi}\right\},\qquad'
         r'I(X;Y)\ln 2\leq 2\pi{\cal C}.',16.9)
p('The preparation and its probabilities must stay fixed during the infimum. The inequality follows by applying page 10 to each profile and discarding the nonnegative relative entropy of the average state. This cost is an information bound. It is not the tensor height of a circuit.')
heading('A sufficient physical comparison')
p('Suppose a physical ball of radius <i>R</i> in a common rest frame contains the experiment in its causal diamond. Assume the physical enclosing wedges are available among the profiles, with vacuum agreement on their joint exteriors. Allow a different positive scale for each null coordinate in each group, and allow independent offsets. In the translation convention of the paired study write')
equation(r'u_j=\alpha_j u_{\rm phys}+u_j^0,\qquad v_j=\beta_j v_{\rm phys}+v_j^0,\qquad'
         r'\alpha_j,\beta_j>0.',15.8)
p('If the geometry intertwines translations, a physical unit displacement in <i>u</i> acts by the original displacement α<sub>j</sub>. The physical generator is therefore α<sub>j</sub><i>P</i><sub>+,j</sub>. Likewise for <i>v</i>. If their sum over all groups is the total physical energy in inverse length units, this profile has')
equation(r'R_{+,j}=\alpha_j R,\qquad R_{-,j}=\beta_j R,\qquad'
         r'{\cal C}\leq R\sum_j(\alpha_j\overline{E}_{+,j}+\beta_j\overline{E}_{-,j})'
         r'=\frac{R\,\overline{E}_{\rm phys}}{\hbar c}.',15.5)
p('No knowledge of the numerical scales is required to infer this upper bound from existence of the profile. A sequence of admissible profiles also suffices if its mean products approach this ceiling from either side and its joint exterior relative entropies tend to zero.')
note('What cannot be omitted',
     'The original interaction has supplied neither the correspondence of these wedges with physical localization nor the identification of total physical energy. A common physical longitudinal wedge family would already suffice, even with no transverse reconstruction.',True)
end([('Physical comparison',pair(14)),('Compatible cuts',pair(7)),('Bekenstein',bek),('Vacuum subtraction',casini)])


begin(12,'Exact example    /    A pair of different frames','A common cut can overcharge the signal',
      'Give the two groups of page 9 the same physical origin, with a rest-frame impulse of energy two and radius one in each. Compare the arithmetic charts by opposite longitudinal boosts.')
p('Write <i>s</i> ≥ 1 for the exponential of the rapidity. On group one use (<i>u,v</i>) = (<i>s u</i><sub>phys</sub>, <i>v</i><sub>phys</sub>/<i>s</i>). Interchange the factors on group two. Each change preserves the wedge at the origin and its vacuum modular group. All transitions take place within one group and remain pointwise.')
equation(r'(R_+,R_-,E_+,E_-)_1=(s,1/s,1/s,s),\qquad (R_+,R_-,E_+,E_-)_2=(1/s,s,s,1/s).',15.8)
p('In the physical frame an exterior right wedge with tip (<i>t,x</i>) must have <i>x</i> ≥ 1 + |<i>t</i>|. Otherwise a detector on the tip time slice sees the front on page 9. Its null thresholds thus satisfy <i>b</i> ≥ 1 and <i>c</i> ≤ −1. Reflection gives <i>a</i> ≤ −1 and <i>d</i> ≥ 1. Applying the two boosts gives the displayed minimum half-widths. Energies scale inversely.')
heading('The cost of requiring a single rectangle')
p('Both common half-widths must be at least <i>s</i>, even after optimizing the centre. The two original null energies summed over the groups are each <i>s</i> + 1/<i>s</i>. For the impulses, or an ensemble of their two overall signs, exact vacuum localization gives')
equation(r'B_{\rm common}=2(s^2+1),\qquad B_{\rm adapted}=4=RE_{\rm phys}.',17)
fr=read_table('frames')
table([('Boost factor','Original energy','Common product','Adapted product','Excess factor')]+
      [(r['boost_factor'],format(float(r['original_energy']),'.3f'),
        format(float(r['shared_product']),'.2f'),r['adapted_product'],format(float(r['excess_factor']),'.3f'))
       for r in fr if r['boost_factor'] in ('1','1.5','2','4','8')],
      [87,100,109,110,U-406],row=21)
p('The products are mean clock costs. At <i>s</i> = 4 they give ceilings of 308.200 and 36.259 bits. The example tests the cost comparison, independently of the much smaller information in a two-label code.')
note('What the example decides',
     'Even a common spacetime event and an unchanged modular dilation do not synchronize null units across disconnected groups. Allowing a separate profile removes the entire discrepancy in this example. Both accounts obey the same physical information inequality.')
end([('Clock weights',pair(6)),('Impulse normalization',pair(12)),('Longitudinal comparison',note_link('fronts',17))])


begin(13,'Beyond frame changes    /    A more stringent test','One modular clock leaves phase freedom',
      'Could the origin wedge, its vacuum flow and the pointwise exchange guarantee the profile comparison? A change of physical chart preserving all three gives a negative answer.')
p('Use the scalar realization on page 7. Write <i>k</i> for the Fourier label dual to log <i>p</i>, with kernel exp(<i>ik</i> log <i>p</i>). For an integer <i>d</i> ≥ 3 let <i>U</i> multiply frequency profiles on each site by the following phase. Use the chart whose pullback of physical one-particle vectors is <i>U</i>.')
equation(r'U(k)=\exp(i\sin(k\log d)),\qquad (U\xi)(p)=\sum_{n\in\mathbb{Z}}b_n\,\xi(d^n p),'
         r'\qquad b_n=J_n(1).',16)
p('Expand exp((<i>z</i> − 1/<i>z</i>)/2) in Laurent powers at <i>z</i> = exp(<i>ik</i> log <i>d</i>). The series converges absolutely in operator norm. The phase commutes with the modular dilation, and the exponent is odd under <i>k</i> reversal, so it commutes with modular conjugation. Its Fock lift preserves the origin wedge, the vacuum and that full clock. It commutes with every site matrix.')
note('A precise distinction',
     'The arithmetic translations and cuts stay fixed as data. The physical translations in this comparison are their conjugates by the lift of <i>U</i>. This is not a symmetry of the marked shifts. Identifying those shifts with physical translations would rule out this chart. The test asks whether the exchange and the origin clock alone imply that identification.',True)
p('On a log-momentum packet narrower than log <i>d</i>, the disjoint copies acquire different null translation phases. A second calibrated cut would eliminate this freedom. A vacuum unitary preserving both the origin wedge and the wedge at (<i>a</i>,0) for <i>a</i> nonzero commutes with their modular generators. Their difference is 2π<i>aP</i><sub>+</sub>. Commuting with all imaginary powers of <i>p</i> forces the multiplier to be constant.')
heading('A detector confined to a physical ball')
equation(r'f(u)=C(u-1)^2(2-u)^2\,1_{[1,2]}(u),\quad C=\sqrt{\frac{105}{2\pi}},'
         r'\qquad g(y)=\sqrt{\frac{5}{\pi}}(1-|y|^2)_+^2.',15.5)
p('Take the physical Weyl wave ξ(<i>p,y</i>) = <i>F</i>(<i>p</i>)<i>g</i>(<i>y</i>) with <i>F</i>(<i>p</i>) = <i>ip</i>∫ exp(<i>ipu</i>)<i>f</i>(<i>u</i>) d<i>u</i>. It is the null-plane limit of real field smears proportional to −<i>f</i>′(<i>u</i>)<i>g</i>(<i>y</i>)δ(<i>v</i>). The support obeys |<i>t</i>| + |<b>x</b>| ≤ 1 + √2 &lt; 3. Smooth approximants inside the radius-three diamond converge in one-particle norm by the finite energy integrals on page 14.')
p('The chart may act only on the unused coset of page 9, with identity elsewhere. This keeps even the previously placed interval contact fixed, while retaining active site transitions on the tested coset.')
end([('Original Fourier convention',em(10)),('Phase example',pair(3)),('Physical smearing',pair(10)),('Scalar theorem',bw)])


begin(14,'Calibration    /    A compact physical experiment','A finite pulse and a working receiver',
      'The example has nonzero readout contrast, equal mean physical null energies and a finite arithmetic energy at every fixed phase setting.')
heading('The energy normalization')
p('Use the vacuum Weyl convention with expectation exp(−||ξ||²/2). Set the mass squared to 124/3 for this comparison. Parseval and the disk integrals of the earlier pulse give')
equation(r'\Vert g\Vert^2=1,\qquad \Vert\nabla g\Vert^2=20/3,\qquad'
         r'E_+=\pi\!\int|f^\prime|^2=1,\qquad'
         r'E_-=\frac{\pi}{4}\!\left(m^2+\frac{20}{3}\right)\!\int f^2=1.',15.5)
p('The physical energy is two. Both longitudinal and transverse mean spatial momenta vanish. In the arithmetic chart the <i>n</i>th term on page 13 has the smear <i>f</i>(<i>u</i>/<i>d</i><super>n</super>). The supports are disjoint, so both energy forms add with squared coefficients. Each term has reciprocal scaling of the two energies.')
equation(r'E_\pm^{\rm ar}=\sum_{n\in\mathbb{Z}}b_n^2 d^{\mp n}'
         r'=I_0\!\left(\sqrt{d}-1/\sqrt{d}\right).',16)
p('For the last equality average the squared modulus of the Laurent series over the circle of radius √<i>d</i>. The integrand is exp((√<i>d</i> − 1/√<i>d</i>) cos θ). Symmetry of the squared coefficients gives the other sign.')
table([('Scale d','Physical energy','Enclosing radius','Arithmetic energy')]+
      [(r['d'],r['physical_energy'],r['physical_radius'],format(float(r['original_energy']),'.5f'))
       for r in read_table('phase')],[82,130,130,U-342],row=21)
heading('A message read by the pulse')
p('Use ξ for the effect <i>E</i> = (1 + Im <i>W</i>(ξ))/2. Prepare the two coherent signals with opposite displacements ±η where η(<i>p,y</i>) = exp(−<i>ip</i>δ) ξ(<i>p,y</i>) for δ = 1/4. They lie in the same physical ball with the same physical energy. Put <i>A</i>(δ) = ∫<i>f</i>(<i>u</i>)<i>f</i>(<i>u</i> + δ) d<i>u</i>. Parseval and integration on the overlap give')
equation(r'{\rm Im}\langle\xi,\eta\rangle=\pi A^\prime(1/4)=-\frac{45603}{262144}.',16)
p('The absolute difference in the two probabilities is exp(−||ξ||²/2) times |sin(2π<i>A</i>′(1/4))|. Cauchy-Schwarz gives ||ξ||² ≤ 1/√12, so the contrast exceeds 0.295. The shifted smears still have disjoint scaled supports. The table concerns wave energies, with no assigned cost for manufacturing the receiver.')
end([('One-particle energy',pair(10)),('Earlier current pulses',prev(5)),('Current localization',em(12))])


begin(15,'Exact localization    /    Why small tails matter','No finite profile contains this receiver',
      'The coefficients decay rapidly. A support proof is needed because a massive field can propagate between different null planes. We use modular analyticity at the two opposite wedges.')
heading('An exterior wedge would force analyticity')
p('The arithmetic wave <i>U</i>ξ belongs to the real standard subspace of the origin wedge, hence is a boundary value from above the positive <i>p</i> axis. If symplectically orthogonal to a right wedge at (<i>b,c</i>), it would belong to its symplectic complement. Removing the phase exp(<i>i</i>(<i>bp</i> + <i>cq</i>)) would then give a lower boundary value by the opposite modular strip criterion.')
p('Pair with a transverse momentum test of compact support having nonzero overlap with the transform of <i>g</i>. The phase and its inverse are locally analytic and bounded there near each <i>p</i> &gt; 0. The upper and lower functions glue across the real interval by equality of their distributional boundary values. Equivalently their piecewise union has zero distributional Cauchy-Riemann derivative. Thus the following function would be real analytic at every positive <i>p</i>.')
equation(r'\sum_{n\in\mathbb{Z}} b_n F(d^n p).',15.7)
heading('A periodic series contradicts the required analyticity')
p('Terms with negative n sum to an entire function by compact convergence. For the rest multiply by <i>p</i><super>4</super> and take the second forward difference of step 2π. With <i>t</i> = <i>d</i><super>n</super> and <i>z</i> = exp(<i>itp</i>), integration by parts gives')
equation(r'p^4 F(tp)/C=(-2p^2/t^2+24/t^4)(z^2-z)-12ip(z^2+z)/t^3.',14.5)
p('Integer frequencies make the exponentials periodic. Dividing the difference by −16π²<i>C</i> leaves a periodic function that would be analytic along the real axis, hence on a uniform strip by compactness.')
equation(r'\sum_{n\geq0}b_n d^{-2n}\left(e^{2id^n p}-e^{id^n p}\right),\qquad'
         r'\frac{7}{8\,2^n n!}\leq b_n\leq\frac{1}{2^n n!}\quad(n\geq1).',15.2)
p('The bounds follow from the alternating Bessel series. The frequencies are distinct for <i>d</i> ≥ 3. The coefficients decay subexponentially in the frequency <i>d</i><super>n</super>, contradicting the exponential bound obtained by shifting the Fourier contour.')
p('Thus in every such exterior a Weyl probe can be rescaled to reverse the sign of <i>W</i>(<i>U</i>ξ). It sends the effect to its complement. A nonzero Weyl displacement has full circle spectrum by conjugating it through all phases. Hence the effect is at distance 1/2 from the commutant by the commutator bound and the scalar approximant 1/2. Every finite profile of component wedges has a common right exterior, using the largest <i>b</i> and smallest <i>c</i>. No such profile contains the receiver.')
end([('Modular strip criterion',em(11)),('Paired region',pair(4)),('Scalar realization',pair(9))])


begin(16,'Allow a different measurement    /    A local estimate','A thin slab loses a fixed coherent signal',
      'A substitute detector might move to follow the signal. We need a uniform bound over all centres.')
note('Uniform approximation by exterior operations',
     'For a fixed one-particle displacement η in a free scalar field of positive mass, consider any longitudinal diamond with both null half-widths at most r, extended over the whole transverse plane. The distance from η to a sum of displacements in the two exterior wedges tends to zero with r, uniformly over all translated centres.')
heading('Removing the Cauchy data in the slab')
p('At the central time the enclosing slab is |<i>x</i> − <i>x</i><sub>0</sub>| ≤ <i>r</i>. Real field and momentum displacements (<i>f,g</i>) have squared one-particle norm, up to the common normalization, given by')
equation(r'\Vert\omega^{1/2}f\Vert_2^2+\Vert\omega^{-1/2}g\Vert_2^2,\qquad'
         r'\omega=\sqrt{m^2-\nabla^2}.',16)
p('First approximate by smooth compact momentum data with symmetric momentum cutoff. The error is independent of the central time by unitary evolution. In this approximation the Fourier transforms of both data are uniformly bounded on one fixed compact set, since the time factors are sines and cosines and the mass is positive.')
p('Let <i>h</i> be one for |<i>x</i>| ≤ 2<i>r</i>, zero for |<i>x</i>| ≥ 1 and log(1/|<i>x</i>|)/log(1/(2<i>r</i>)) in between. Take <i>r</i> &lt; 1/2. Its norm in the fractional Sobolev space of order one half tends to zero. Indeed its ordinary squared norm tends to zero by domination and, with unitary Fourier transform,')
equation(r'\int |k|\,|\widehat{h}(k)|^2\,dk\leq\frac{\pi}{\log(1/(2r))}.',16)
p('Extend the same radial profile into the upper half-plane. Its Dirichlet energy is the right side by polar integration. Minimizing at each Fourier frequency by exponential decay gives the left side as the minimum possible extension energy.')
heading('Uniformity in space and time')
p('Multiply both data by <i>h</i>(<i>x</i> − <i>x</i><sub>0</sub>). The one-particle norm of these data is bounded by a constant times the half-order norm of <i>h</i>. For the field use convolution in longitudinal momentum, the triangle inequality and bounded original momenta. For the momentum datum use the positive mass. Translation adds only a phase.')
p('Subtract these small data. The remainder vanishes on a larger slab and splits into left and right Cauchy data. Smooth approximation puts their Weyl operators in the respective exteriors. Removing the initial approximation proves the claim.')
end([('Scalar wedge identification',pair(9)),('Spatial locality',pair(12)),('Joint region',pair(4))])


begin(17,'Operational lower bound    /    All receivers in the profile','Keeping a readable signal costs energy',
      'Keep the two physical preparations of page 14. In the arithmetic coordinates they are opposite coherent displacements by the transformed wave. Allow the receiver to depend on the scale d.')
p('Write <i>A</i><sub>d</sub> for either arithmetic null energy from page 14. Permit any finite grouping of the scalar species, even after a common real orthogonal change of the internal basis. The grouping is independent of momentum. Give each group its own endpoints as on page 10. If the original wave has squared internal weights <i>w</i><sub>j</sub> summing to one, the mean product is')
equation(r'B_d=A_d\sum_j w_j(R_{+,j}+R_{-,j}),\qquad'
         r'A_d=I_0(\sqrt{d}-1/\sqrt{d}).',16.8)
heading('A bound on arbitrary effects')
p('An exterior displacement leaves the vacuum statistics of the receiver unchanged. Replacing a coherent displacement by another at one-particle distance ε changes any event probability by at most √(1 − exp(−ε²)) ≤ ε, by the coherent overlap formula. Thus approximation of the positive displacement by exterior data within ε limits the contrast between the two signs to 2ε.')
p('Fix ε &lt; 0.1. Truncate the expansion of <i>U</i>η at |<i>n</i>| ≤ <i>N</i> with norm error below ε/3, uniformly in <i>d</i>. This is possible because the coefficients are absolutely summable and each dilation is unitary. Each retained term is a longitudinal Lorentz boost of the fixed wave η.')
p('Call a group narrow if both half-widths are at most <i>r</i><sub>0</sub><i>d</i><super>−N</super>. Undoing any retained boost gives a diamond of both half-widths at most <i>r</i><sub>0</sub>, at a possibly different centre. Page 16 therefore approximates the retained terms by exterior displacements. Choose <i>r</i><sub>0</sub> small enough for total error below ε/3. The errors add with the absolute coefficients within a group and in quadrature across groups with their weights.')
equation(r'\sum_{j\ {\rm not\ narrow}}w_j\leq\frac{B_d\,d^N}{r_0 A_d}.',16.4)
p('Replace the remaining groups by vacuum. This costs at most the norm of η times the square root of the displayed weight, using the full wave there. If <i>B</i><sub>d</sub> is less than a sufficiently small constant times <i>A</i><sub>d</sub><i>d</i><super>−N</super>, the error is below ε/3. Hence no such joint receiver can reach contrast 0.2.')
note('Consequence',
     'There exist constants <i>a</i> &gt; 0 and <i>N</i> independent of the scale and decoder such that contrast 0.2 requires <i>B</i><sub>d</sub> ≥ <i>a A</i><sub>d</sub> <i>d</i><super>−N</super>. Adding exterior penalties preserves the lower bound.')
end([('Causal slabs',pair(4)),('Physical pulses',pair(10)),('Earlier support tests',note_link('fronts',20))])


begin(18,'Operational upper bound    /    The leading growth is sharp','Another receiver reaches the same rate',
      'Use a fixed arithmetic detector in the radius-three slab. It only needs the central term of the transformed wave to retain contrast above 0.2.')
p('Take the effect on page 14 with the original arithmetic wave ξ in place of the transformed detector. The imaginary part of its pairing with a current displacement is local in the null coordinate by Parseval. The shifted signal has support [3/4, 7/4] before rescaling. For <i>d</i> ≥ 3 all its dilates except the central one are disjoint from [1,2]. Therefore')
equation(r'{\rm Im}\langle\xi,U\eta\rangle=J_0(1)\,\pi A^\prime(1/4),\qquad'
         r'e^{-\Vert\xi\Vert^2/2}\left|\sin(2J_0(1)\pi A^\prime(1/4))\right|>0.227.',15.2)
heading('The exterior correction remains bounded')
p('The common arithmetic slab has product 6<i>A</i><sub>d</sub>. Its left exterior lies in the commutant of the origin wedge <i>M</i>. All signal dilates are on the positive ray, so the left correction is zero. The right exterior is contained in <i>M</i>. Relative entropy there is at most the relative entropy on <i>M</i>, unchanged by the vacuum-preserving phase of page 13. The coherent half-line formula gives')
equation(r'D_M=2\pi\int u\,dE_+(u)\leq 2\pi\cdot 7/4,\qquad'
         r'\frac{D_{L^\prime}+D_N}{4\pi}\leq 7/8.',16.2)
p('Weyl conjugation preserves each wedge algebra, giving cyclicity and separation. For the operator domains on page 10, smooth the shifted smear and cancel its integral by subtracting a matching multiple of <i>L</i><super>−1</super><i>h</i>(<i>u/L</i>), with smooth unit-integral <i>h</i> in (1,2). The wave then vanishes quadratically at zero momentum. The extra opposite energy is of order 1/<i>L</i> and the half-line cost of order 1/<i>L</i>². At fixed <i>d</i> the scaled sums converge by factorial decay. Pass the bounds to the limit by continuity of outcome probabilities. This use of page 10 includes its form limits.')
heading('One number summarizing the comparison')
p('Let <i>C</i><sub>d</sub> be the infimum of the mean product plus the joint exterior correction over all page 17 profiles and binary effects achieving contrast at least 0.2. The lower and upper bounds give')
equation(r'a A_d d^{-N}\leq C_d\leq 6A_d+1,\qquad'
         r'\lim_{d\to\infty}\frac{\log C_d}{\sqrt{d}}=1.',17)
p('Indeed the circular average defining <i>I</i><sub>0</sub>(<i>x</i>) is at most exp(<i>x</i>). A fixed arc near zero gives a lower bound by a positive constant times exp((1 − ε)<i>x</i>) for any ε &gt; 0. Polynomial losses do not affect the limit. The same limit holds for the uncorrected mean product.')
p('The physical signal retains energy two and fits in a ball of radius three. This divergence quantifies the missing comparison. It concerns a family of possible identifications of the same arithmetic data with spacetime.')
end([('Half-line energy',mod(3)),('Coherent interval calculation',prev(4)),('Energy and length',pair(14))])


begin(19,'Conclusion    /    The physical question left open','What would close the comparison?',
      'The exchange aligns connected sites once it is assigned pointwise physical action.')
table([('Test','Result'),
       ('All joint rational transitions','Two independent invariant signs on active pairs'),
       ('Operations inside the joint orbits','No exact transverse momentum shear'),
       ('Each reduced prime fixes an offset','A constant offset on primitive labels'),
       ('Scalar fields with pointwise exchange','Common placement inside each connected group'),
       ('Available physical wedge profiles','The physical information coefficient follows'),
       ('Origin clock and pointwise exchange alone','No uniform cost bound even at fixed contrast')],
       [229,U-229],right=[],row=21)
heading('What the obstruction excludes')
p('The phase family preserves the arithmetic data, vacuum, origin wedge and site matrices as it varies the physical translations. The cost of reading the two signals can exceed any fixed multiple of their physical energy times radius.')
p('This result is for the specified profile receivers. Operators mixing positions or a preparation principle excluding these signals could change it. The phase scale parametrizes the physical assignment.')
heading('A sufficient target for Adelic ATG')
p('It suffices to realize the physical measurements at the cost on page 11, including exterior leakage. Vanishing average error in total variation also suffices by continuity of mutual information for finite alphabets.')
equation(r'I(X;Y)\leq\frac{2\pi R\,\overline{E}_{\rm phys}}{\hbar c\,\ln 2}\quad{\rm bits}.',16.8)
p('Thermodynamic entropy requires a further comparison, for example reliably readable microcanonical labels. The free scalar examples test identifiability. They do not violate a physical entropy bound or derive a microscopic preparation for the fields.')
note('Next test',
     'Does the original arithmetic preparation supply a calibrated family of localized matter probes whose translated copies stay localized at a second, independently measured cut? Page 13 shows why identifying both wedge clocks would eliminate the phase ambiguity.')
end([('Physical comparison',pair(14)),('Earlier bound',prev(8)),('Bekenstein (1981)',bek),('Casini (2008)',casini)])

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
