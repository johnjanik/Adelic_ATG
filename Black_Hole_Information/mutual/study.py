from pathlib import Path
from math import log10
import csv, tempfile
scratch=tempfile.TemporaryDirectory(prefix='atg-mutual-')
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
c.setTitle("Can two probes certify a displacement?")
c.setAuthor("Adelic ATG · black hole information")
c.setSubject('Independent preparations, arithmetic contact and rigid relative motion')
M=48; R=W-M; U=R-M
ink='#142D42'; teal='#096B63'; orange='#97411F'; grey='#435E70';line='#C9DAD9';pale='#EDF6F4';faint='#F5F7F9';light='#F9EFE8'
formulas=[]
revision='d62ef43b0ddd22d0eb3c8337cc28ca232e33b696'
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
    text(R,36,'TWO PROBES    /   %02d  OF  18'%i,'SB',8.1,grey,'right')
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
    text(M,807,'Adelic ATG   /   Can two probes certify a displacement?','Sans',8.1,grey)
    text(R,807,'Baseline   '+revision[:7],'Mono',8.1,grey,'right')
    c.linkURL('https://github.com/johnjanik/Adelic_ATG/tree/'+revision,(R-104,H-812,R,H-797),relative=0)
    c.showPage()
em=lambda pg:note_link('emergence',pg)
mark=lambda pg:note_link('marking',pg)
detect=lambda pg:note_link('detectors',pg)
front=lambda pg:note_link('fronts',pg)
contact=lambda pg:note_link('continuous',pg)
second=lambda pg:note_link('second-cut',pg)
origin=lambda pg:note_link('common-origin',pg)
def read_table(filename):
    with open(filename+'.csv',encoding='utf8') as fd:
        return list(csv.DictReader(fd))


begin(1,'Result    /    Two independently prepared matter systems','Can two probes certify a displacement?',
      'A mutual interaction can test a shared arithmetic position convention without using either reconstructed translation. Identifying it with physical coincidence remains a separate question.')
note('Main result',
     'Compare two ways to reach the same rational endpoint. In one trial the first probe takes a direct step. In the other it takes two successive steps. Its partner supplies the same opposite step both times. The relative phase of the routes is measurable even when neither probe has an absolute phase reference.')
heading('The first usable comparison')
p('For a concrete two-body contact built from the existing rational arrows, use the total step 3/2. The first probe can reach it via 2 followed by 3/4. Restrict both trials to records that allow both routes. At pulse strength 8 the magnitude of the imaginary part of the reference correlation exceeds 0.000503. The calculation includes the infinite rational sum.')
equation(r'\mathrm{route\ ratio}=\frac{a(3/4)\,a(2)}{a(3/2)}.',17.5)
p('Here <i>a</i> is the phase actually applied to the first probe’s marked steps. The partner phase cancels. Two total steps with arbitrary intermediate ratios suffice for the exact phase test under the hypotheses on pages 5 and 6.')
table([('Question','Answer','Pages'),
       ('Can two arms compare routes?','Yes, with a prepared asymmetry','2-4'),
       ('Do the phases then agree?','Up to scale on a common scalar sector','5-6'),
       ('Can the data test spatial overlap?','Yes, in the marked current coordinate','7-9'),
       ('Is physical rigidity automatic?','A common change of phase defeats it','10-12'),
       ('What does the earlier exchange do?','A reciprocal contact reveals the phase','13-16'),
       ('Can a finite test certify every phase?','Small signals obstruct uniform inference','17-18')],
      [201,242,U-443],right=[2],row=23)
note('What would close the physical argument?',
     'It would suffice to show that independently disjoint matter profiles give zero in every normalized contact test in the physical position representation. A uniqueness theorem then fixes both scalar position coordinates up to common dilation and signs. The existing preparation principles do not require that correspondence.',True)
end([('Previous question',second(18)),('Arithmetic exchange',front(2)),('Marked multiplication',mark(3)),('Current line',em(10))])


begin(2,'Inputs    /    What is known before contact?','Independent systems and marked steps',
      'Use two copies of the measured arithmetic window. The two input density operators factor. Neither input contains the displacement of the other.')
p('Write <i>x</i> for the real coordinate in the arithmetic window and <i>y</i> for its finite component. With <i>L</i><sub>j</sub> the least common multiple through <i>j</i>, the window, trace and arithmetic probability law are')
equation(r'0<x\leq1,\quad y\in L_{\lfloor1/x\rfloor}\widehat{\mathbf{Z}},\qquad'
         r'd\tau=\frac{dx\,dy}{V},\quad d\psi=\frac{dx\,dy}{Zx}.',16)
p('Take the identity coefficient first on the crossed product. The finite Haar measure has mass one on the integral adèles. The normalizers are approximately 0.602409 and 0.968574. Real window position <i>x</i> and the later current coordinate <i>u</i> have different definitions.')
heading('Same endpoint, same admitted inputs')
p('Let <i>w</i><sub>q</sub> multiply both window coordinates by a positive rational <i>q</i>, with compression at the two ends. Its source projection is <i>P</i><sub>q</sub>. Write <i>h</i><sub>q</sub> and μ<sub>q</sub> for the trace and arithmetic mass of that source. A word with first step <i>d</i> and total <i>T</i> has the identity')
equation(r'w_{T/d}w_d=w_T P_d,\qquad P=P_T P_d,\qquad v=w_T P.',17)
p('The intermediate point must stay in the window. More steps add source projections for all prefix products. Any finite list has positive joint mass. Take a small real interval away from zero where all the real endpoints lie below one, then require a common finite multiple of all denominators and depth divisors.')
heading('What counts as a phase observation?')
p('Allow a scalar phase on each controlled step, written <i>a</i>(<i>q</i>) or <i>b</i>(<i>q</i>). Use unit phase at 1 and complex conjugation on inversion. This models coherent access to the two quadratures. A phase on a discarded Kraus branch is invisible. It cannot be inferred by this method.')
p('The product correlation of two contractions <i>v</i> and <i>w</i>* needs only local readings. For its real part add the correlations of their two real parts and their two imaginary parts. For its imaginary part subtract the two mixed correlations in the appropriate order. Each local Hermitian contraction <i>D</i> has a binary implementation with effects (1 ± <i>D</i>)/2. The trials can be independent.')
note('Scope of the algebraic experiment',
     'The two systems start independently. Coherent access to the steps, the interaction and joint comparison of the outcomes are experimental choices. No spatial shift or second cut appears in these instructions.')
end([('Window and arrows',em(4)),('Actual compressed product',mark(3)),('Local realization',detect(20)),('Preparation',second(2))])


begin(3,'Two-body design    /    No auxiliary record','An opposite pair gives a signal',
      'The first experiment uses only the two matter systems. It is a choice of interaction available from the marked arithmetic data. Pages 13-16 separately test the earlier three-arm pulse.')
p('Use the same trace weights as in the earlier contact. Write the opposite-step interaction as')
equation(r'F=\sum_{q>1}\lambda_q(w_q\otimes w_q^*+w_q^*\otimes w_q),'
         r'\qquad \lambda_q=h_q^2 h_{q^2}.',16.5)
p('The series converges absolutely. For a reduced <i>q</i> = <i>a</i>/<i>b</i> &gt; 1, the real source lies below <i>b</i>/<i>a</i> and its finite component must be divisible by <i>b</i>. Hence the weight is at most 1/(<i>V</i>³<i>a</i>⁴). Even the arbitrary scalar used to represent one arrow line cancels in its tensor product with its adjoint when the two copies use the same marked identification.')
heading('The control matters')
p('In the state ψ on both arms, opposite steps leave the product density unchanged. Every pulse is stationary and the off-diagonal correlation below stays zero. Instead use the original trace on arm A and ψ on B. These are independent states. Starting with two arithmetic states, a local filter with Kraus operator √<i>x</i> on A gives exactly the trace on success, with probability <i>V</i>/<i>Z</i> = 0.6219541769. The flag must be counted.')
equation(r'\rho=\tau\otimes\psi,\qquad X=v\otimes v^*,\qquad'
         r'C(s)=\rho(e^{isF} X e^{-isF}).',16)
p('Use the matched projection from page 2 on both arms. For <i>T</i> &gt; 1, only the term reversing the total step can contribute to the first derivative. The trace mass is the same at both ends. The arithmetic mass at the forward endpoint is divided by <i>T</i>. Consequently')
equation(r'C(0)=0,\qquad C^\prime(0)=-i\lambda_T(1-T^{-1})\,\tau(P)\psi(P).',17)
p('The effect also holds for an arbitrary finite list of intermediate points. For <i>T</i> below one replace the weight by that of its inverse and retain the signed factor. The derivative is nonzero for every nonidentity total.')
note('Why this is useful',
     'A common measurement phase multiplies the direct and divided paths alike. The signal can therefore compare routes without a prior transport convention. Reversing the prepared state asymmetry changes the response, which is a check on its source.')
end([('Trace weights',front(2)),('Original states',em(4)),('Position events',detect(11)),('Two earlier senders',front(5))])


begin(4,'Finite strength    /    A bound for the full rational sum','How large is the two-body signal?',
      'At strength 8 the measured signal is bounded away from zero for several routes even after allowing every higher commutator. The bounds below apply to the reference phase.')
p('Use <i>B</i> = 0.027 and <i>E</i> = 0.00000675. Direct summation of the earlier window integrals through numerator 32 gives')
equation(r'\|F\|\leq2\sum_{q>1}\lambda_q<B,\qquad'
         r'\rho(F^2)=\sum_{q>1}\lambda_q^2 h_q\mu_q(1+q^{-1})<E.',15.5)
p('The tail bounds are 1/(<i>V</i>³·32²) and 2/(7<i>V</i>⁷·32⁷) by page 3 and counting at most <i>a</i> denominators. The script bounds logarithms by a rational series and includes the depth tail. All unphased word expectations are real, so only odd orders affect the imaginary part.')
heading('Control the terms beyond first order')
p('Put <i>p</i> = τ(<i>P</i>)ψ(<i>P</i>). The arithmetic density gives ρ(<i>XY</i>) = <i>T</i>ρ(<i>YX</i>) and ρ(<i>X</i>*<i>X</i>) = <i>p</i>/<i>T</i>. At odd order <i>n</i> the two end terms in the nested commutator thus differ by a known factor. Cauchy–Schwarz bounds their combined magnitude and bounds each interior term with one power of <i>F</i> on each side. The result is')
equation(r'|\rho(\mathrm{ad}_F^n X)|\leq (T-1)\sqrt{Ep/T}\, B^{n-1}'
         r'+(2^n-2) E B^{n-2}\qquad (n\geq3,\ n\ \mathrm{odd}).',15.1)
p('Multiply by 8<super>n</super>/<i>n</i>! and sum. After order three replace the interior coefficient by 2<super>n</super>. From order five onward use the geometric ratio (16<i>B</i>)²/42.')
table([('Total','First step','Then','Linear term','Error at most','Certified |Im|'),
       ('3/2','Direct','-','0.00180440','0.00011744','0.00168696'),
       ('3/2','2','3/4','0.00061090','0.00010784','0.00050306'),
       ('3/2','5/2','3/5','0.00016069','0.00010134','0.00005936'),
       ('4/3','Direct','-','0.00018502','0.00010422','0.00007945')],
       [62,80,57,95,100,U-394],right=[1,2,3,4,5],row=22)
p('The linear column is rounded for display. Error bounds round up and final guarantees down. The split trials compare against a direct trial on the same restricted cells. Their smaller input mass explains the reduced linear term.')
note('A correlation and a probability',
     'Randomly choose one of the two local quadrature products contributing to the imaginary part and include its sign. The resulting ±1 mean is half the imaginary part. Its probability of +1 differs from one half by one quarter of the tabulated magnitude.')
end([('Shell integrals',em(4)),('Earlier tail estimate',front(7)),('Original pulse convention',front(5))])


begin(5,'Phase comparison    /    Use the partner only once per trial','What the route measurement fixes',
      'Use reproducible coherent steps. Compare their phases against a fixed interaction.')
p('For fixed total <i>T</i>, an A path with factors of product <i>T</i> and a B path of the same product, use the B adjoint in the joint observable. Match every source projection before comparing. Divide the complex derivative by its unphased value from page 3. The resulting number is')
equation(r'Z(\mathbf{q},\mathbf{r})=\prod_i a(q_i)\ \overline{\prod_j b(r_j)},\qquad'
         r'\prod_i q_i=\prod_j r_j=T.',16.8)
p('This follows by pulling out scalars. At any strength with nonzero reference correlation, division by that correlation works too. Dividing two matched trials eliminates it. In particular, changing A alone compares the two-step phase to the direct one, independently of the B phase.')
equation(r'\frac{Z((d,T/d),(T))}{Z((T),(T))}=\frac{a(d)a(T/d)}{a(T)}.',17)
heading('A test of multiplicativity without knowing a clock')
p('Compare a path beginning with successive ratios <i>r</i> and <i>q</i> against one beginning with <i>qr</i>. Complete both with <i>T</i>/(<i>qr</i>). Include all the intermediate source tests on both sides. Equality of the two readings gives')
equation(r'a(qr)=a(q)a(r).',17)
p('One fixed nonidentity total suffices if arbitrary intermediate rational steps are allowed. Repeat on B. All these overlaps have positive mass by page 2. Conversely, characters on the positive rationals give the same result on any two routes with the same endpoints. This is an exact theorem for scalar step phases. It imposes no uniform lower bound on the signal.')
heading('Alignment between the systems')
p('Compare the direct response with its known unphased derivative at two totals, for instance 3/2 and 4/3. Agreement tests equality of the A and B characters at those totals. Their logarithms have irrational ratio by unique prime factorization. Page 6 explains what makes that sufficient for a shared scale.')
note('The arithmetic exception',
     'The sign given by parity of the exponent of 5 is a character. It passes every route comparison and is 1 at both totals. Thus exact agreement on these tests alone cannot enforce ordinary continuity in the real logarithm.',True)
end([('Polar multiplications',mark(3)),('Character problem',mark(7)),('Scalar freedom',em(15)),('Original phase example',second(14))])


begin(6,'The continuous sector    /    A precise condition','When only a common scale remains',
      'Ask whether a fixed arithmetic character can act as a change of phase on the very same normalized scalar waves. Scalar unitarity in that sector has strong consequences.')
p('Set κ(<i>q</i>) = log(<i>q</i>)/(2π) and use positive rational labels of height at most <i>L</i>, the maximum of numerator and denominator. Omit 1. Let <i>m</i><sub>L</sub> count the labels above 1. Give each label and its inverse the weight max(<i>q</i>,1/<i>q</i>)/(2π<i>m</i><sub>L</sub>). The earlier primitive-pair theorem gives Lebesgue measure on compact frequency bands.')
equation(r'\sum_q \eta_{q,L} a(q)\phi(\kappa(q))\longrightarrow'
         r'\int m_A(k)\phi(k)\,dk,\qquad |m_A|=1\ \mathrm{a.e.}',15.7)
p('This is the transfer condition for all continuous compact tests φ, and likewise for B. It says the mixed matrix elements against the original reference waves give a unitary scalar multiplier. It is stronger than knowing the covariance of the new waves alone.')
heading('Why real continuity now follows')
p('Approximate the limiting multiplier on a band by a continuous function <i>g</i>. The sampled mean square of the difference from <i>a</i> tends to the integral of the squared difference from the multiplier, by expanding the square. Use a continuous nonnegative cutoff equal to one on the band.')
p('For any fixed rational <i>r</i>, the same error with labels <i>rq</i> is bounded by a constant times the error on a larger band at height <i>H</i>(<i>r</i>)<i>L</i>. Multiplication is injective, heights are submultiplicative and the ratio of label counts is bounded. A possible omitted identity has negligible weight. Apply this to the character equation and let the approximation error go to zero.')
equation(r'm_A(k+\kappa(r))=a(r)m_A(k)\quad\mathrm{a.e.}\qquad(r\in\mathbb{Q}_{>0}).',15.9)
p('Translation is continuous in local mean square. Since the multiplier has modulus one, <i>a</i> must be continuous at the identity in log topology. Its extension to the real line is a continuous character. The sampled limit is therefore the same character. Agreement at the two totals of page 5 gives')
equation(r'a(q)=b(q)=e^{i\ell\kappa(q)},\qquad m_A(k)=m_B(k)=e^{i\ell k}.',16.4)
p('This is a common shift of logarithmic position and hence a common dilation. No imaginary powers of either proposed translation generator entered the proof. Preserving this continuous sector is a hypothesis on the implemented comparison.')
end([('Height law',em(5)),('Ordered covariance',em(6)),('Real character orbit',mark(6)),('Log phase freedom',em(15))])


begin(7,'Reconstruction    /    Combine independently measured correlations','A test for overlap without a shift in space',
      'Use a single rational step d in A and vary the earlier step q. A mutual experiment now reads a Fourier coefficient of the product of two position profiles.')
p('Write <i>z</i> for log position. Let <i>g</i> and <i>h</i> be real profiles in this coordinate and use the unitary Fourier transform with positive sign. For the current these are smear profiles. To convert a wave amplitude to a smear transform divide by the known Mellin factor −Γ(1 − <i>ik</i>) exp(π<i>k</i>/2) on the selected current line. Begin on compact frequency bands.')
p('Take the A path (<i>q</i>,<i>d</i>), the B direct path (<i>dq</i>), and the common restrictions of page 2. Exclude the identity total. Multiply each normalized answer by its known input weights and sum. For the phases of page 6 the common character cancels in each term.')
equation(r'S_L(d)=\sum_{q:\,dq\ne1}\eta_{q,L}\ \overline{\widehat h(\kappa(dq))}'
         r'\,\widehat g(\kappa(q))\,Z((q,d),(dq)).',16)
p('For fixed <i>d</i> the extra label may require a higher cutoff. There is no projection back to the original list. With continuous compact test transforms, the height law and Plancherel give')
equation(r'S(d)=\int\overline{\widehat h(k+\kappa(d))}\widehat g(k)\,dk'
         r'=\int e^{-i\kappa(d)z}\overline{h(z)}g(z)\,dz.',16)
p('The limiting functional extends to arbitrary square-integrable profiles by approximation, with the limit taken first on each compact test. An unknown common shift in <i>z</i> affects only the phase of this product transform. Since the product is integrable and the rational frequencies are dense, Fourier uniqueness gives')
equation(r'S(d)=0\ \mathrm{for\ all}\ d\quad\Longleftrightarrow\quad'
         r'g(z)h(z)=0\ \mathrm{a.e.}',16.7)
heading('A calculation on primitive rational labels')
p('Take both transforms equal to the triangular function with peak 1 at zero and endpoints ±0.18. At <i>d</i> = 2 the continuum answer is 0.07310745955. Summing the signed label pairs up to height 768 gives 0.07310615224. The sum involves 358,814 labels before omitting the identity total.')
note('What is measured',
     'This is classical processing of normalized responses. Once the phases pass page 6, the sum can be calculated from the input weights alone. Its vanishing says nothing by itself about the probability of a raw transition in a single physical trial.')
end([('Primitive labels',em(5)),('Mellin conversion',second(11)),('Coherent probes',em(7)),('Marked shifts',mark(3))])


begin(8,'Uniqueness    /    A sufficient physical principle','Disjointness would fix both charts',
      'For scalar waves only, the yes-or-no question of contact is enough. The contact strength, pulse velocity and the values of any proposed translation are unnecessary.')
note('Hypothesis to test',
     'Whenever two physically disjoint matter smears are prepared, every normalized overlap of page 7 vanishes. Require this for arbitrary smooth compact smears in the two systems. This is a relation between physical localization and a specific family of arithmetic comparisons.')
p('Let <i>U</i><sub>A</sub> and <i>U</i><sub>B</sub> carry physical log smears to the two marked log-smear spaces. Allow real-preserving scalar unitaries commuting with the given common modular dilations, which translate log position. Equivalently they are unimodular spectral multipliers, also unitary on ordinary log-position square-integrable functions because the current norm has a scalar frequency weight.')
heading('First prove that the two unitaries agree up to a sign')
p('By page 7 disjoint inputs have disjoint images. For every bounded multiplication operator <i>M</i><sub>b</sub> in the marked coordinate it follows that')
equation(r'\langle h,U_B^*M_b U_A g\rangle=0\quad\mathrm{if}\quad gh=0.',16)
p('The statement extends by density. Approximate disjointly supported inputs first by restrictions to disjoint compact subsets and then by smooth tests in disjoint neighborhoods. Thus the displayed operator preserves every measurable support and is a multiplier. At <i>b</i> = 1 it also commutes with log translations. Its multiplier must be constant, giving a sign by reality.')
heading('Then prove that this common unitary is a log shift')
p('Write <i>U</i> for one of them. Conjugating any multiplier by <i>U</i> in this direction still gives a multiplier. In particular the exponential functions have fixed characters under log translations. An eigenfunction with that character is unique up to a scalar, since division by the exponential gives a translation-invariant function.')
equation(r'U^* M_{\exp(i t z)} U=c(t) M_{\exp(i t z)},\qquad |c(t)|=1.',16.4)
p('The group law and strong continuity make <i>c</i> a continuous character. Remove the corresponding shift from <i>U</i>. What remains commutes with every exponential multiplier and every translation, so is a constant sign. Both position coordinates therefore agree up to a single common dilation. The argument needs only one implication about disjointness.')
end([('Scalar phase class',em(15)),('Logarithmic coordinate',second(11)),('Earlier two-pulse rigidity',second(16))])


begin(9,'Rigid motion    /    What counts as a certificate?','Compare shape as well as position',
      'A common position scale makes translation of one profile relative to the other a well-defined property. Overlap alone does not establish equality of shape.')
p('Take two real smears <i>f</i> and η with bounded support in the positive ray, extended by zero to the full line. They can be recovered as functions of <i>u</i> = exp <i>z</i> from their scalar smear transforms in a common chart. Assume a nonzero common integral, fixing a global sign if the experiment allows one. Define')
equation(r'F_j=\int u^j f(u)\,du,\qquad H_j=\int u^j\eta(u)\,du,\qquad'
         r'\delta=(F_1-H_1)/F_0.',16)
p('The full-line check for a rigid shift to the left is the following family of identities, including the zeroth moment.')
equation(r'H_n=\sum_{j=0}^{n}\binom{n}{j}(-\delta)^{n-j}F_j'
         r'\quad(n\geq0)\quad\Longleftrightarrow\quad \eta(u)=f(u+\delta)\ \mathrm{a.e.}',15.3)
p('Necessity follows by a change of variable. For sufficiency the signed difference from the proposed translate integrates to zero against every polynomial. Polynomial approximation on a compact set containing both supports forces equality. This also detects clipping at the origin. A common dilation rescales δ and all lengths together.')
heading('Return to the earlier two pulses')
p('Normalize the polynomial detector to integral one for the shape comparison.')
equation(r'f(u)=30(u-1)^2(2-u)^2\,{\bf 1}_{[1,2]}(u),\qquad \eta(u)=f(u+1/4).',16)
table([('Observable','Detector','Signal'),
       ('Support','[1, 2]','[3/4, 7/4]'),
       ('First moment','3/2','5/4'),
       ('Second central moment','1/28','1/28')],
      [242,125,U-367],row=21)
p('The formulas verify all moments. Low moments can reject rigidity. Certifying it for unknown shapes requires more than the phase trials or these few moments.')
note('No clock has been used as a ruler',
     'The measured displacement is one quarter of the detector width in the marked chart. The next test is whether all physical realizations of the experiment must give this conclusion.')
end([('Original pair',origin(14)),('Probability edges',second(9)),('Rigidity by moments',second(16)),('Mellin map',second(11))])


begin(10,'Physical ambiguity    /    Hold the abstract experiment fixed','An undetectable common change of chart',
      'Keep every arithmetic mark, interaction and readout fixed in the abstract experiment. Change the assignment of both independent systems to physical current waves by the same unitary.')
p('Use the phase from the second-cut study on each scalar channel. Write λ for its parameter, unrelated to the rational weights. It commutes with dilations, preserves real smears and the origin half-line and sends the Fock vacuum to itself. On smears with upper endpoint <i>b</i> the transformation reads')
equation(r'm_\lambda(k)=\frac{\lambda-ik}{\lambda+ik},\qquad'
         r'(U_\lambda f)(u)=-f(u)+2\lambda u^\lambda\int_u^b v^{-\lambda-1}f(v)\,dv.',16)
p('It is a superposition of contractions and zero above <i>b</i>. Take λ &gt; 1/2 to keep the marked energy of the example finite. Conjugating a placement by the tensor product of the two Fock lifts preserves independent preparation and every joint probability. This includes adaptive protocols by applying the same conjugation to each conditional operation.')
heading('A direct obstruction to any rigid displacement')
p('For a real compactly bounded smear define the polynomial expression below. Unlike a variance divided by the mass, it remains defined if the zeroth moment vanishes. Expanding a translate shows invariance for every real displacement.')
equation(r'D(f)=F_0 F_2-F_1^2,\qquad \widetilde F_j=d_{j+1}F_j,\qquad'
         r'd_z=\frac{\lambda-z}{\lambda+z}.',16)
p('The transformed moments follow by exchanging integrals. For the two unit-integral profiles on page 9 the original invariants agree. Their first moments squared differ by 11/16. The new difference is')
equation(r'D(U_\lambda f)-D(U_\lambda\eta)'
         r'=\frac{11}{16}(d_1d_3-d_2^2)=-\frac{11}{16}\frac{8\lambda}{(\lambda+1)(\lambda+2)^2(\lambda+3)}.',16)
p('It is strictly negative, including at λ = 1 where the transformed integrals vanish. Thus the two new physical smears cannot be translates at any distance, even allowing a sign change. At λ = 1 the difference is −11/144.')
note('Why the two phase tests give different answers',
     'Rephasing individual step controls while holding the interaction fixed changes the route test. Reassigning the entire arithmetic experiment to physical waves preserves its abstract products. No experiment internal to that description can distinguish equivalent assignments unless the physical dictionary is constrained.',True)
end([('Localized phase',second(14)),('Marked energy',second(15)),('Earlier chart freedom',origin(13)),('Scalar commutant',em(15))])


begin(11,'A stronger control    /    Keep a working physical interaction fixed','Even a local mixer can miss the change',
      'One might object that the preceding construction moves the contact along with the apparatus. A working interaction that stays exactly fixed still permits the same ambiguity.')
p('Use two independent copies of a scalar current with the same real multiplicity space. A constant rotation of the two fields acts at each position. Its Fock lift preserves interval algebras jointly and commutes with applying the same scalar phase on the two lines. It can even transfer an entire wave to the other line.')
equation(r'R=\exp(J\otimes C),\qquad J(e_A)=e_B,\quad J(e_B)=-e_A,\quad C=C^*.',16)
p('Here <i>C</i> is any bounded real symmetric operator on the internal labels. The rotation has cosine on the diagonal and opposite sine entries off diagonal. It commutes with the common phase because it acts only on those labels and the two system indices.')
heading('Use the earlier arithmetic matrix')
p('As an example set <i>C</i> = 8<i>G</i> in the real multiplicity representation of the trace-weighted exchange. This is the contact matrix from page 13 used on internal labels, as in the earlier homogeneous model. It is a test of identifiability, with no assertion that this rotation is the original local pulse.')
p('Use the real state vector <i>e</i> in that representation and the receiving direction <i>v</i> = <i>Ge</i> divided by its norm. The nonzero second moment of the exchange makes this well-defined. The transferred amplitude has a definite sign since the norm of 8<i>G</i> is below 0.216.')
equation(r'c=\langle v,\sin(8G)e\rangle\geq'
         r'8\left(1-\frac{0.216^2}{6}\right)\|Ge\|>0.',16.8)
p('In A send the opposite coherent waves of the previous detector experiment in direction <i>e</i>, with vacuum in B. Test the same binary receiver in B in direction <i>v</i>. In the original wave normalization the absolute difference in probabilities is')
equation(r'e^{-35/(96\pi)}\left|\sin\!\left(2c\frac{45603}{262144}\right)\right|>0.',16.5)
p('The inequality uses 0 &lt; <i>c</i> ≤ 1. The displaced waves and receiver use the profile of page 9 with its previous overall amplitude restored. Applying the same scalar phase to both inputs and readouts preserves this contrast and all joint histories. The nonzero difference of shape invariants on page 10 persists under common amplitude rescaling.')
end([('Internal representation',contact(3)),('Trace weights',front(2)),('Original contrast',second(8)),('Scalar channels',origin(7))])


begin(12,'A distinguishing experiment    /    One shifted coefficient','What an actual phase error looks like',
      'Two separated test functions show why checking only the unshifted inner product cannot supply physical localization. The extra rational shifts carry information.')
p('Take the unit-integral smear <i>f</i> of page 9 on [1,2] and <i>h</i>(<i>u</i>) = <i>f</i>(<i>u</i> − 2) on [3,4]. Their pointwise product is zero. To test the hypothesis of page 8, consider a chart from physical smears to marked smears given by the phase on page 10. Write <i>F</i>(<i>z</i>) for the Mellin integral of <i>f</i> against <i>u</i><super>z−1</super>.')
equation(r'A_h=2\lambda\int_3^4 v^{-\lambda-1}h(v)\,dv,\qquad'
         r'(U_\lambda h)(u)=A_h u^\lambda\quad(0<u<3).',16)
p('The other transformed function vanishes above 2. Using the moment formula at complex index with positive real part gives the mixed overlap at frequency <i>k</i> = κ(<i>d</i>).')
equation(r'\int_0^\infty (U_\lambda f)(u)(U_\lambda h)(u)u^{-ik}\frac{du}{u}'
         r'=A_h\,\frac{ik}{2\lambda-ik}\,F(\lambda-ik).',16.7)
p('The unshifted coefficient vanishes by unitarity. For <i>d</i> = 2 the right side is nonzero since the phases on the positive first pulse lie on an arc of length <i>k</i> log 2 &lt; π. The checks integrate the real smears independently.')
rows=[('Parameter λ','Unshifted','Shift 2','Shift 3','Shift 17')]
for param in ['0.51','1.0','2.0','4.0']:
    rr={q['shift']:float(q['formula']) for q in read_table('support') if q['lambda']==param}
    rows.append([param,'0']+['%.8f'%rr[d] for d in ('2','3','17')])
table(rows,[116,92,96,96,U-400],row=22)
heading('Now change the actual controlled steps')
p('Insert the same phase on each marked step in both devices, leaving the coefficients of their interaction unchanged. Put <i>x</i> = κ(<i>T</i>/<i>d</i>)/λ and <i>y</i> = κ(<i>d</i>)/λ. The distance of the split-to-direct ratio from one is exactly')
equation(r'\frac{2|xy(x+y)|}{\sqrt{(1+x^2)(1+y^2)(1+(x+y)^2)}}.',16.5)
p('Every nontrivial split of a nonidentity total detects this family. For the reciprocal experiment at total 27/8 via 2 and λ = 1, the distance is 0.00345924. The raw signal must still be multiplied by the response of the interaction.')
end([('Physical placement',second(14)),('Moment rigidity',second(16)),('Marked multiplication',mark(3))])


begin(13,'Earlier matter contact    /    How much is already available?','The original exchange has a blind spot',
      'Return to the original two arithmetic matter arms A and B with their internal tracial record R. Only the two matter systems will be read. The initial law is the product of their three indicated states.')
equation(r'\rho=\psi_A\otimes\tau_R\otimes\psi_B,\qquad'
         r'J_t=w_t\otimes w_t\otimes w_{1/t^2},\qquad G=\sum_{t>1}\lambda_t(J_t+J_t^*).',15.6)
p('Each term has rational degree (<i>t</i>,<i>t</i>,1/<i>t</i>²), meaning the three ratios of its marked arrows. Products multiply these degrees and taking the state discards all nonidentity degrees. The opposite test <i>X</i> = <i>v</i> on A and its adjoint on B has degree (<i>T</i>,1,1/<i>T</i>).')
heading('An exact zero at every pulse strength')
p('If the trace slot is unread, the product of all the ratios in it must be one. With this orientation the net ratio on each other arm is then also one. It cannot cancel the degree of <i>X</i>. Thus the correlation vanishes for every nonidentity total and every strength. The same proof applies with diagonal insertions and internal modular waits. If distinct trace slots are used for the two orientations, both products must separately be one.')
p('There is also a continuous ambiguity. On each slot conjugate by a power of its window position, <i>x</i><super>iα/(2π)</super>. This sends a step to exp(<i>i</i>ακ(<i>t</i>)) times itself, preserving both states and the position projections. The interaction stays fixed whenever')
equation(r'\alpha_A+\alpha_R=2\alpha_B.',17)
p('The two matter scales can be different. A relative rescaling changes the width of just one of two equal-width pulses. Retaining the original orientation alone therefore cannot guarantee a common scale. This statement leaves intact the earlier nonzero changes of diagonal position probabilities.')
heading('Reversing the roles')
p('Interchanging A and B while keeping R gives a second equation, α<sub>B</sub> + α<sub>R</sub> = 2α<sub>A</sub>. Together these force equality. The next page tests whether the same shared record can make that difference measurable.')
note('What has been added?',
     'The reversed pulse uses the same numerical weights and the two identical arithmetic species. It is a second possible wiring. Products of the original joint steps and diagonal controls have only their original degrees and cannot synthesize the reversed degrees.',True)
end([('Original pulse',front(2)),('Position signals',front(5)),('Joint degrees',origin(2)),('Other phase records',second(14))])


begin(14,'Reciprocal contact    /    Share the trace record without reading it','Two orientations reveal a correlation',
      'Let K denote the reversed joint step and G′ its weighted sum with adjoints. Use the symmetric interaction H = G + G′ on one trace slot. No adjustment of the rational weights is needed.')
equation(r'K_t=w_{1/t^2}\otimes w_t\otimes w_t,\qquad'
         r'H=G+G^\prime,\qquad T=t^3,\qquad t>1.',16.2)
p('Let <i>P</i> contain the source restrictions for the desired path, meaning it is the product of those projections and the tests at <i>t</i>, <i>t</i>² and <i>T</i>. For the numerical tests also include 2 and 3. Take <i>v</i> = <i>w</i><sub>T</sub><i>P</i>, <i>X</i> = <i>v</i> on A and its adjoint on B, and identity on R.')
heading('Extract the exact second-order term')
p('At order two the only degrees cancelling <i>X</i> are those of <i>J</i><sub>t</sub>* and <i>K</i><sub>t</sub>. Indeed their middle labels must cancel and the resulting first label is the inverse cube. Write <i>J</i> and <i>K</i> for these two unstarred steps. Put <i>M</i> = ψ(<i>P</i>).')
equation(r'\rho(X J^* K)=\rho(X K J^*)=t^{-3}h_t M^2=:D_t.',16.8)
p('On A the two reverse paths have intermediate points at <i>t</i> or <i>t</i>² times the initial lower point. Both are admitted. Their common final projector has arithmetic mass <i>M</i>/<i>T</i>. On B the beginning projector has mass <i>M</i>. The middle projections have equal trace. The density changes by <i>t</i> on either forward joint step, so cycling the exterior terms gives')
equation(r'-\rho([J^*,[K,X]])=(1-t^{-1})\{t\rho(XJ^*K)-\rho(XKJ^*)\}'
         r'=\frac{(t-1)^2}{t}D_t.',15.7)
p('The reverse nesting has the same expectation by the Jacobi identity, since <i>X</i> commutes with the state density. The two terms cancel the Taylor factor 1/2. The same mixed derivative occurs for sequential pulses on the shared record.')
equation(r'\rho(e^{isH}X e^{-isH})=s^2 c_t+O(s^4),\qquad'
         r'c_t=\lambda_t^2 h_t M^2\,\frac{(t-1)^2}{t^4}>0.',16.8)
p('For the unphased test, swapping the matter arms takes <i>X</i> to its adjoint and fixes the state and <i>H</i>. The expectation is real. Since all unphased word expectations are real it is even in strength. This proves the stated fourth-order remainder. The route phase multiplies the entire expression.')
p('Two choices <i>t</i> = 3/2 and 4/3 now give totals 27/8 and 64/27 with incommensurate logarithms. Thus this experiment can replace the opposite-pair device in the phase tests of pages 5 and 6. It directly supplies only cube totals. Using page 7 as written requires the two-body experiment or reconstruction of missing coefficients from separately verified step data.')
end([('Weights',front(2)),('Density ratios',em(4)),('Admitted paths',mark(3)),('Common slot example',origin(2))])


begin(15,'Sensitivity    /    Keep every term of the interaction','A finite test without taking a derivative',
      'An arbitrarily weak derivative could be inaccessible. Here a finite combination of pulse strengths bounds the unphased mean strictly away from zero. The guarantee includes all unused inputs.')
p('For <i>t</i> = 3/2 the common ψ mass is 0.01984547203. The table records the coefficient on page 14. Each interval follows by partitioning the inverse real coordinate into shells at all rational marks, integrating with outward rounding and retaining the infinite tail.')
rr=read_table('contact')
table([('Joint ratio t','Total T','Common mass','Lower endpoint','Upper endpoint')]+
      [[r['t'],r['total'],'%.8f'%float(r['common_mass']),r['lower'],r['upper']] for r in [rr[i] for i in (0,1,2,6)]],
      [80,73,99,122,U-374],row=21)
heading('Interpolate in squared strength')
p('Let <i>C</i>(<i>s</i>) denote the correlation on page 14. It vanishes at zero. Use <i>m</i> strengths and combine the observed correlations with signed weights. Interpolation of <i>C</i>(√<i>u</i>)/<i>u</i> at zero gives')
equation(r's_j=8j/m,\quad u_j=s_j^2,\quad w_j=\frac{1}{u_j}\prod_{\ell\ne j}'
         r'\frac{u_\ell}{u_\ell-u_j},\quad \widehat c=\sum_{j=1}^m w_j C(s_j).',16)
p('The formula is exact through degree 2<i>m</i> in strength. The same norm bound as on page 4 gives a commutator norm at most 0.108 for <i>H</i>. With <i>n</i> = 2<i>m</i> + 2, the sum of the absolute even tails gives')
equation(r'|\widehat c-c_t|\leq\sum_j |w_j|\frac{(0.108s_j)^n}{n!}'
         r'\frac{1}{1-(0.108s_j)^2/((n+1)(n+2))}.',16)
p('At six settings the error is below 1.462 × 10<super>−16</super>. Choose the setting with probability proportional to the absolute weight and retain its sign. For <i>t</i> = 3/2 the resulting real correlation exceeds 1.579 × 10<super>−10</super>. For <i>t</i> = 4/3 the same test gives a positive result. A local binary product implementation has half that mean.')
note('If only square labels can be reversed',
     'The third arm of the original interaction supplies square ratios through its individual factors. With independent access to the factors one can build the reversed sum restricted to square labels. The same coefficient survives at square t. At 16/9 twelve settings guarantee a correlation above 2.79 × 10<super>−25</super>. Constructibility in the algebra gives no practical price guarantee.')
end([('Original moment bounds',front(7)),('Arm slices',front(10)),('Frequency extraction',detect(11)),('Square labels',origin(3))])


begin(16,'Exact example    /    A controlled restriction','A 32-state check on the mechanism',
      'For one separately isolated harmonic the active graph reduces to two three-state systems. This gives a second way to verify the sign, the common-record requirement and the signal size.')
p('Use <i>t</i> = 3/2. Isolate the original harmonic and its reversal by arithmetic frequency averaging. Restrict the generator before evolution. For each matter system use four levels starting from <i>E</i>, and on the trace slot use two levels starting from <i>D</i>.')
equation(r'E=(1/4,8/27]\times 24\widehat{\mathbf{Z}},\qquad'
         r'D=(1/2,2/3]\times 2\widehat{\mathbf{Z}}.',16.8)
p('Multiply by successive powers of <i>t</i> to form the levels. They are disjoint within each tower. The finite divisibilities place every level in the window, and the source <i>E</i> also admits 2 and 3. With <i>p</i> = ψ(<i>E</i>) and <i>h</i> = τ(<i>D</i>) we have')
equation(r'p=\frac{\log(32/27)}{24Z},\qquad h=\frac{1}{12V},\qquad p_0=p^2h/t^3.',16)
heading('Each row has two endpoints and one common neighbor')
top=y+8
for j,(left,middle,right,mass) in enumerate([('(0, 0, 3)','(1, 1, 1)','(3, 0, 0)','Middle mass   t p₀'),('(0, 1, 3)','(2, 0, 2)','(3, 1, 0)','Middle mass   p₀ / t')]):
    a=top+35*j
    for x1,x2 in [(M+78,M+129),(M+203,M+254)]:
        segment(x1,a+12,x2,a+12,ink,1.5)
    for n,lab in enumerate([left,middle,right]):
        x=M+4+125*n
        bar(x,a,74,24,light if n==1 else pale)
        text(x+37,a+15,lab,'SB',10,orange if n==1 else teal,'center')
    text(R-7,a+15,mass,'Sans',9.3,ink,'right')
y=top+76
p('Labels give A, R and B levels. Both endpoints in either row have unconditional mass <i>p</i><sub>0</sub>. Only their symmetric sum couples to the middle, with matrix element √2 times the original weight. The antisymmetric difference stays fixed. The real endpoint coherence summed over the two trace levels is')
equation(r'C_{\rm cell}(s)=\frac{p_0}{2}(t+t^{-1}-2)\sin^2(\sqrt{2}\lambda_t s).',16.6)
p('The 32 by 32 calculation gives 7.34942 × 10<super>−10</super> at strength 8 and a peak 1.82459 × 10<super>−7</super> at strength 197.8674. This includes the small probability of occupying the towers. One orientation alone gives zero.')
note('A separate check',
     'The restriction uses frequency selection and spatial projections. The estimates on page 15 require neither. The stronger restricted response is not an estimate of the unrestricted value.')
end([('Frequency selection',detect(11)),('Cell arithmetic',em(4)),('Earlier finite contact',front(5))])


begin(17,'Limits    /    Replication and finite precision','What survives replication?',
      'Two routes can have the same algebraic product but different experimental visibility. It matters whether the intermediate operation is completed inside each arithmetic preparation.')
heading('Make the product before taking a fluctuation limit')
p('After the contact, use independent copies of the complete trial. Each raw factor of nonidentity degree has zero mean because the joint interaction preserves the product of ratios. For the split path of total <i>T</i> the three degrees are <i>d</i>, <i>T</i>/<i>d</i>, 1/<i>T</i>. If none is 1, no proper nonempty subset has product 1.')
p('Let <i>Y</i>, <i>Z</i> be the first two factors on A and <i>W</i> the opposite factor on B. Write <i>F</i><sub>n</sub> for a sum over independent output copies divided by √<i>n</i>. Only equal copy indices contribute.')
equation(r'\langle F_n(Y)F_n(Z)F_n(W)\rangle=\frac{\langle YZW\rangle}{\sqrt{n}},'
         r'\qquad \langle F_n(YZ)F_n(W)\rangle=\langle YZW\rangle.',15.8)
p('Ordinary separate fluctuations lose this phase test. The composite measurement keeps it. The replicated contact data do not prescribe the latter measurement.')
heading('Why small absolute errors cannot ensure rigidity')
p('Write <i>H</i>(<i>d</i>) for rational height. For the matched two-step trials, let <i>D</i> be the density of the product state against normalized product trace. It has finite square norm since the squared arithmetic density integrates, up to normalization, to the sum of reciprocals of the least common multiples. For any unitary pulse <i>U</i>,')
equation(r'|\rho(U X U^*)|\leq\|D\|_2\sqrt{\tau^{\otimes 2}(X^*X)}'
         r'\leq\frac{\|D\|_2}{\sqrt{V H(d)}}.',16.1)
p('The source is inside <i>P</i><sub>d</sub>. For <i>d</i> below 1 use trace invariance under inversion. At height cutoff <i>L</i> use phase 1 up to √<i>L</i> and the phase of page 10 above it. For fixed total <i>T</i> a changed two-step signal requires <i>H</i>(<i>d</i>) &gt; √<i>L</i>/<i>H</i>(<i>T</i>). Thus even the supremum of the absolute changes tends to zero, at least as fast as a constant times <i>L</i><super>−1/4</super>.')
p('Yet only order <i>L</i> out of order <i>L</i>² labels retain the original phase. The packet limit has the new phase. At <i>L</i> = 1024 in the band 1 &lt; <i>q</i> ≤ 4, the unweighted root mean square change is 0.39313 for λ = 0.51. The exact theorem used a fixed preparation and normalized comparisons. It did not give uniform stability for changing controls.')
p('In particular the success of any finite list of tests cannot exclude a new preparation agreeing exactly on every tested label and taking different phases on all higher labels. Dividing by the known small responses removes this ambiguity in an exact infinite experiment and amplifies absolute errors in a finite one.')
end([('Individual fluctuations',em(6)),('Replica limit',em(7)),('Earlier finite-precision test',second(17)),('Window',front(2))])


begin(18,'Conclusion    /    What the arithmetic geometry can establish','The next physical test is coincidence',
      'Arithmetic contacts can compare phases before any spatial translation is chosen.')
table([('Data or experiment','Conclusion','Pages'),
       ('Original orientation, trace unread','Opposite-step reading is zero','13'),
       ('Reversed roles on fresh trace slots','Still zero','13'),
       ('Two orientations on one trace slot','Positive second-order reading','14-16'),
       ('Opposite pair, trace against arithmetic','Positive magnitude at first order','3-4'),
       ('All paths and scalar unitary transfer','Common phase up to dilation','5-6'),
       ('Rationally shifted mixed data','Disjointness in the marked coordinate','7'),
       ('Physical disjointness forces zero tests','Common scalar chart up to scale and signs','8'),
       ('A fixed local linear mixer alone','Relative shape can still change','10-12')],
      [209,245,U-454],right=[2],row=23)
heading('What was achieved without a second ruler?')
p('The route tests require coherent control and multiple trials. For an explicit pair of pulses, using the resulting common arithmetic chart gives a shift of one quarter of the first width. The scalar phase obstruction to this calibration is detectable if it acts on the actual step coefficients.')
heading('What is still missing?')
p('The comparison rules permit the stationary control and the reciprocal experiment. They require neither a specific interaction nor faithful transfer into the measured continuous sector. No controlled tensor height is established for the infinite normalized family.')
p('A physical upper bound on information still follows if an independently calibrated exterior is supplied, as in the preceding study. Physical length, total energy and thermodynamic entropy remain open.')
note('A sharper question',
     'Can one derive from the microscopic matter dynamics that two preparations with disjoint physical support give zero for all shifted, normalized arithmetic comparisons? The scalar uniqueness theorem on page 8 needs only that implication. A finite experiment would also need a bound on the amplification of errors when dividing by small responses.')
end([('Earlier exterior bound',second(7)),('Second clock',second(18)),('Scalar ambiguity',origin(13)),('Current placement',em(12))])

c.save()
with fitz.open(tmp/'body.pdf') as pdf:
    for pg,rect,data in formulas:
        with fitz.open(stream=data,filetype='pdf') as src:
            pdf[pg].show_pdf_page(rect,src,0)
    pdf.save('mutual.pdf',garbage=4,deflate=True,use_objstms=1)
with fitz.open('mutual.pdf') as pdf:
    for pg in pdf:
        assert len(pg.get_links())>=3 and '\ufffd' not in pg.get_text()
        assert all(ch[1] for span in pg.get_texttrace() for ch in span['chars']),pg.number+1
scratch.cleanup()
