from pathlib import Path
import csv, tempfile
scratch=tempfile.TemporaryDirectory(prefix='atg-coincidence-')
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
c.setTitle("Can matter define separation?")
c.setAuthor("Adelic ATG · black hole information")
c.setSubject('Arithmetic transfer, modular delay and the geometry of the reversible comparison')
M=48; R=W-M; U=R-M
ink='#142D42'; teal='#096B63'; orange='#97411F'; grey='#435E70';line='#C9DAD9';pale='#EDF6F4';faint='#F5F7F9';light='#F9EFE8'
formulas=[]
revision='c1584810c54f1d7f346bc8bc9114461032503a98'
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
    text(R,36,'COINCIDENCE    /   %02d  OF  18'%i,'SB',8.1,grey,'right')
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
    text(M,807,'Adelic ATG   /   Can matter define separation?','Sans',8.1,grey)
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

mutual=lambda pg:note_link('mutual',pg)

begin(1,'Result    /    Adelic matter and separation','Can matter define separation?',
      'Two nonzero preparations can be separated by a comparison built from the arithmetic exchange. Ordinary silence of the exchange itself is too strong. Physical separation remains an additional identification.')
note('The question without a position coordinate',
     'Choose a family of comparisons and their reverses. Say that a pair is separated if no finite sequence has a transition amplitude from one preparation to the other, including the empty sequence. This is a test of what the comparisons can connect. It uses no spatial labels.')
heading('Two outcomes on the continuous scalar sector')
p('With two rational steps, 3/2 and 4/3, the algebra of the tested comparisons has a sharp alternative. For the monotone spectral readings on pages 7-9, a single nonconstant response to the arithmetic attenuation allows every nonzero pair to be connected. If even one nonzero pair stays separated, both readings must give the reversible steps up to scale.')
p('In that case the joint spectral representation of those steps gives a measurable line. For every separated pair the earlier arithmetic overlap vanishes at every rational modular frequency. Writing the two profiles in the resulting coordinate as <i>g</i> and <i>h</i>, this means')
equation(r'S_r=\int_{\mathbb{R}} e^{-i\kappa_r z}\overline{h(z)}g(z)\,dz=0,\qquad'
         r'\kappa_r=\frac{\log r}{2\pi},\quad r\in\mathbb{Q}_{>0}.',16.5)
table([('Test','Finding','Pages'),
       ('Original marked step','The source loss survives the contact','2-3'),
       ('Silence over a delay interval','Only a zero input passes all labels','4-6'),
       ('Finite repeated comparisons','Either a support algebra or full mixing','7-10'),
       ('Reversible part of the contact','A signed integral and a finite experiment','11-12'),
       ('Resolution and stability','Two ratios suffice, precision is costly','13-15'),
       ('Independent physical position','A common phase still changes the answer','16-18')],
      [183,257,U-440],right=[2],row=23)
note('Scope',
     'A fixed modular origin and the tests above are experimental choices. Physical locality of one coherent sum of the two steps on every input pair would suffice in the real scalar model. The present rules permit a phase assignment violating that locality even for disjoint physical smears.',True)
end([('Previous question',mutual(18)),('Arithmetic interaction',front(2)),('Polar shift',mark(3)),('Continuous packets',mark(21))])


begin(2,'Microscopic input    /    Keep the original interaction','One transition of the actual exchange',
      'Extract one tag from the three-arm pulse using the initial product state. A tag here is an orthogonal record of a rational step on the other two arms.')
p('Use the real arithmetic window coordinate <i>x</i> in (0,1] and the integral finite adèle <i>y</i>. Write <i>L</i><sub>m</sub> for the least common multiple through <i>m</i>. At <i>m</i> = floor(1/<i>x</i>) require <i>y</i> divisible by <i>L</i><sub>m</sub>. Its normalized trace τ and state ψ use densities 1/<i>V</i> and 1/(<i>Zx</i>) against the Haar product. Only the identity coefficient contributes.')
p('For each positive rational <i>q</i> let <i>w</i><sub>q</sub> be the compressed dilation, <i>P</i><sub>q</sub> its source and <i>h</i><sub>q</sub>, μ<sub>q</sub> its trace and state source masses. In the state Hilbert space the normalized vectors below are orthonormal. Denote projection onto their closed span by <i>E</i>.')
equation(r'e_q=w_q\Omega_\psi/\sqrt{\mu_q},\qquad B_r=Ew_r E,\qquad'
         r'B_r e_q=b(r,q)e_{rq},\qquad b(r,q)=\frac{\psi(P_q P_{rq})}{\sqrt{\mu_q\mu_{rq}}}.',15.4)
p('This uses the survival of both endpoints in a product. Any finite set of marks has positive common source. Its real coordinate can be sufficiently small, and a common finite multiple suffices for the finite component. Thus every weight is strictly positive and at most one.')
heading('Take a matrix element on the other two arms')
equation(r'G=\sum_{r>1}\lambda_r(J_r+J_r^*),\qquad J_r=w_r\otimes w_r\otimes w_{1/r^2},'
         r'\quad\lambda_r=h_r^2 h_{r^2}.',15.6)
p('With the established product ψ, τ, ψ let the last two slots start in their state vector, labelled 0. Select as the other tag the normalized vector obtained by their forward step at <i>r</i> &gt; 1. Its squared norm before normalization is <i>h</i><sub>r</sub>μ<sub>r²</sub>/<i>r</i>². Orthogonality leaves just one harmonic. In tag order 0, <i>r</i> the compression of <i>G</i> is')
equation(r'H_r(v,w)=\gamma_r(B_r^*w,B_r v),\qquad'
         r'\gamma_r=\lambda_r\sqrt{h_r\mu_{r^2}}/r.',16)
p('Both diagonal blocks vanish. The first derivative of the full pulse between these tags is exactly −<i>i</i> times its corresponding block. Finite-support entries are correlations of the original arrows. Evolution generated by the compressed matrix requires separate control. It is not generally the compression of the evolved pulse.')
note('What is prepared',
     'The second port is a specified joint vector of the two auxiliary arms. The formula gives an available matrix element in the state representation. Tracing out both arms in their original state would omit this information.')
end([('Window',em(4)),('Compressed multiplication',mark(3)),('Weights and arms',front(2)),('Earlier experiment',mutual(13))])


begin(3,'Limit    /    The scalar packet space','Separate the shift from its attenuation',
      'Use modular frequency k = log(q)/(2π). At this stage k is a frequency of the measured clock. We do not use a spatial variable or translations generated by two cuts.')
p('For a continuous compact profile <i>f</i> form a packet with coefficients <i>a</i><sub>n</sub>(<i>q</i>)<i>f</i>(κ<sub>q</sub>). We use the following two established nonnegative weights. Their squared measures on <i>k</i> converge locally to Lebesgue measure.')
heading('Two preparations already in the program')
p('<b>Height.</b> For reduced <i>q</i> = <i>a/b</i> with max(<i>a</i>,<i>b</i>) ≤ <i>L</i>, omit 1 and take the squared weight max(<i>q</i>,1/<i>q</i>)/(2π<i>m</i><sub>L</sub>), where <i>m</i><sub>L</sub> counts the labels above one. The count grows quadratically.')
p('<b>Heat.</b> Let the prime exponents be independent differences of two Poisson counts, each of mean <i>s</i>μ<sub>p</sub>. For the resulting rational <i>Q</i><sub>s</sub> multiply its probability masses by √(2πσ²<i>s</i>)/(2π), where σ² = 2Σ μ<sub>p</sub>(log <i>p</i>)². This gives the squared weights as <i>s</i> increases. Both preparations have inversion symmetry.')
heading('What the packet matrix elements converge to')
equation(r'\nu_{r,n}=\sum_q a_n(q)a_n(rq)b(r,q)\,\delta_{\kappa_q},\qquad'
         r'\nu_{r,n}\ \longrightarrow\ \beta_r(k)\,dk.',15.7)
p('The convergence is along a common subsequence for all rational labels. The earlier positive compression theorem gives the following form on complex scalar profiles. All results below hold for every such limit.')
equation(r'T_r=V_{\kappa_r}M_{\beta_r},\qquad (V_a f)(k)=f(k-a),\qquad'
         r'0<\beta_r(k)\leq1\quad\mathrm{a.e.}',16.5)
p('Here <i>M</i> denotes multiplication. The density is bounded below on each compact frequency band. This follows from the common-source estimate, with a positive fraction of admissible labels left at each fixed ratio. For height packets, restricting the input height by the height of <i>r</i> suffices. For heat packets, the unweighted shifts converge coherently.')
note('Relation to the earlier overlap',
     'We apply this matrix to the spectral profiles used in the overlap test. On the current line of the previous study, divide wave amplitudes by the Mellin factor −Γ(1 − <i>ik</i>) exp(π<i>k</i>/2) on compact frequency bands to obtain smear transforms. Existence of a scalar packet limit does not establish that every physical preparation occupies that sector.')
end([('Height law',em(5)),('Heat law',mark(12)),('Real transport',mark(13)),('Positive compression',mark(21)),('Overlap',mutual(7))])


begin(4,'Arithmetic estimate    /    Step 1 of 2','Why large frequencies are suppressed',
      'The loss of amplitude in the original step has more structure than positivity. For every fixed r > 1 its limiting density has exponential moments of all orders in modular frequency.')
equation(r'\int_{\mathbb{R}} e^{t|k|}\beta_r(k)\,dk<\infty\qquad (0\leq t<\infty).',17.5)
p('Fix a reduced rational <i>r</i> = <i>A/B</i> &gt; 1. Write the input <i>q</i> = <i>a/d</i> in lowest terms. For large <i>q</i>, use <i>u</i> = 1/<i>x</i> and <i>n</i> = ceil(<i>q</i>). The part of the window with <i>q</i> ≤ <i>u</i> &lt; <i>q</i> + 1 has target depth one. At the source, divisibility by both <i>d</i> and <i>L</i><sub>n</sub> suffices. Consequently')
equation(r'D_j(d)=\frac{L_j}{\gcd(d,L_j)},\qquad'
         r' Z\mu_q\geq\frac{\log(1+1/q)}{d D_n(d)}\geq\frac{1}{2qdD_n(d)}.',16)
p('The denominator <i>d</i>′ of <i>rq</i> divides <i>Bd</i> and is at least <i>d/A</i>. For this mark we must have <i>u</i> ≥ <i>rq</i>. Retain only integrality at the target and the full source condition. On shell <i>m</i> ≤ <i>u</i> &lt; <i>m</i> + 1 we need divisibility by lcm(<i>d</i>′,<i>L</i><sub>m</sub>). Since <i>D</i><sub>m</sub>(<i>d</i>′) ≥ <i>D</i><sub>m</sub>(<i>d</i>)/<i>B</i>,')
equation(r'Z\mu_{rq}\leq \sum_{m\geq\lfloor rq\rfloor}\frac{1}{m d^\prime D_m(d^\prime)},\qquad'
         r' b(r,q)^2\leq\frac{\mu_{rq}}{\mu_q}\leq 2ABq\sum_{m\geq\lfloor rq\rfloor}\frac{D_n(d)}{m D_m(d)}.',15.5)
heading('Count primes newly required by the deeper shell')
p('Fix 1/<i>r</i> &lt; θ &lt; 1. For sufficiently large <i>q</i>, each such <i>m</i> has <i>n</i> ≤ θ<i>m</i>. Every prime between θ<i>m</i> and <i>m</i> absent from the denominator adds an independent divisibility requirement, giving')
equation(r'\frac{D_n(d)}{D_m(d)}\leq W_m(d)=\prod_{\theta m<p\leq m}'
         r'\left(\frac{1}{p}+(1-\frac{1}{p})\,\mathbf{1}_{p\mid d}\right).',16)
p('The denominator can absorb every new prime. Page 5 controls that event by averaging over the preparation. For the other tail let <i>v</i> = 1/(<i>rq</i>) be large. The change of variables by a dilation gives μ<sub>1/<i>v</i></sub> = μ<sub><i>v</i></sub>/<i>v</i>. Switching the smaller source in the bound yields')
equation(r'b(r,q)^2\leq\mu_q/\mu_{rq}=\mu_{rv}/(r\mu_v).',16)
heading('Example for r = 2 and θ = 3/4')
table([('Shell m','New primes','Height bound factor','Heat bound factor')]+
      [(a['shell'],a['primes'],a['height_factor'],a['heat_factor']) for a in read_table('primes')[::2]],
      [88,103,159,U-350],row=20)
p('The factors are the products of 2/p and 2/3 over the new primes, before the constants in the bounds on page 5. They illustrate the averaging step.',size=11.6,lead=14.2)
end([('Source law',front(2)),('Common-source estimate',mark(5)),('Reflected products',mark(6))])


begin(5,'Arithmetic estimate    /    Step 2 of 2','Average the divisibility requirements',
      'The two preparations use quite different arithmetic weights. Both give the decay needed for an analytic response to a relative modular delay.')
p('Use a band <i>X</i> ≤ <i>q</i> ≤ <i>eX</i> for large <i>X</i>. Let <i>N</i><sub>m</sub> be the number of primes in the product on page 4. For either packet, uniformly in its cutoff and large <i>m</i>,')
equation(r'\sum_{X\leq q\leq eX} a_n(q)^2 W_m(d_q)\leq C(2/3)^{N_m}.',16.6)
p('<b>Height.</b> Each weight squared is at most <i>CX/L</i>². Drop coprimality and allow <i>L</i> numerators for each denominator through <i>L/X</i>. Expand the positive product. Requiring any subset of the primes to divide the denominator reduces the count bound <i>L/X</i> by their product. This gives a bound by <i>C</i> times the product of 2/<i>p</i> − 1/<i>p</i>², sufficient for the displayed inequality.')
p('<b>Heat.</b> Condition on all exponents except the one at 2. A unit interval of log labels admits at most two values there. Each has probability at most <i>C</i>/√<i>s</i>, by the largest Poisson atom and convolution. This cancels the packet normalization. For large <i>m</i> the remaining primes in the product are odd. Their exponents are independent, each negative with probability at most 1/2. The mean per factor is at most (1 + 1/<i>p</i>)/2 ≤ 2/3.')
heading('Sum over the shells and pass to the limit')
p('Use Cauchy–Schwarz in the measure on page 3. Put the squared loss on the input weight. The sum of the output weights squared is bounded on any unit log band by the same counting arguments with the product removed. For the band <i>I</i><sub>X</sub> in frequency this gives')
equation(r'\nu_{r,n}(I_X)^2\leq C_r X\sum_{m\geq\lfloor rX\rfloor}'
         r'\frac{(2/3)^{N_m}}{m}\leq C_r^\prime e^{-c_r\sqrt{X}}.',16.4)
p('Indeed the prime number theorem gives <i>N</i><sub>m</sub> asymptotic to (1 − θ)<i>m</i>/log <i>m</i>, eventually larger than √<i>m</i>. Summation and any polynomial factors cost only a decrease in the positive exponent constant. Invert the labels and put the loss on the output weight for the negative tail.')
note('Consequence',
     'The limit has no atoms at band endpoints. Sum the resulting bounds with X = exp(j). An exponential in |k| is only a power of X on each band, proving page 4. The constants need not be uniform as r approaches one.')
end([('Height distribution',em(5)),('Heat packets',mark(11)),('Packet normalization',mark(12))])


begin(6,'Time dependence    /    Test the original pulse','Silence throughout a delay interval',
      'Vary the modular delay of one preparation and take the first-order amplitude to the other one with the selected tag. Exact cancellation throughout any interval has a strong consequence.')
p('Write <i>f</i> and <i>l</i> for the two scalar frequency profiles. Assume both are bounded and square integrable. With <i>s</i> the signed modular delay in units such that the input phase is exp(<i>isk</i>), divide the amplitude by its nonzero tag rate. The result is')
equation(r'A_r(s)=\langle l,T_r M_{e^{isk}}f\rangle='
         r'\int_{\mathbb{R}} e^{isk}\beta_r(k)\overline{l(k+\kappa_r)}f(k)\,dk.',16.6)
p('By the exponential moments this extends to an entire function of complex <i>s</i>. For fixed <i>r</i> the identity theorem and uniqueness of the Fourier transform of an integrable function give')
equation(r'A_r=0\ \mathrm{on\ an\ open\ interval}\quad\Longleftrightarrow\quad'
         r'\overline{l(k+\kappa_r)}f(k)=0\quad\mathrm{a.e.}',15.8)
p('Strict positivity of the source density is essential here. The reverse tag gives the negative shift with a translated positive density and has the same conclusion.')
heading('If every tag is silent')
p('The integral below depends continuously on the real shift <i>a</i> by continuity of translations on square-integrable functions. Vanishing for the dense set of signed shifts makes it zero everywhere. Integration over all shifts then gives, by Tonelli’s theorem,')
equation(r'0=\int_{\mathbb{R}}da\int_{\mathbb{R}}|l(k+a) f(k)|\,dk'
         r'=\left(\int |l|\right)\left(\int |f|\right).',16)
p('Two nonzero inputs would give a strictly positive or infinite integral. In particular no pair of nonzero bounded profiles passes the full interval test. The delay intervals may depend on the tag.')
heading('For compact smears even one tag suffices')
p('Fourier transforms of nonzero, compactly supported log smears are bounded on the real line and entire, hence nonzero almost everywhere. Unimodular changes of their phases retain this property on the real line. Each fixed tag has a response with at most isolated real zeros.')
note('Physical limit of this argument',
     'The delay is a modular displacement of the input. A transition amplitude with a selected record is not a spacelike signalling test. This result rules out using that particular silence criterion to identify separated compact smears.',True)
end([('First-order contact',mutual(3)),('Spatial contrast',mutual(11)),('Current and smear',mutual(7))])


begin(7,'A test without positions    /    The allowed comparisons','What can a comparison connect?',
      'Keep a common modular origin. Ask which pairs of input and output records can be connected by finite compositions of two spectral measurements of the exchange.')
p('On the scalar packet space, form the two-port matrix after taking the limit of its entries. Identifying the two ports uses the marked scalar labels. It requires no proposed physical chart. In the pair of fibers labelled <i>k</i> and <i>k</i> + κ<sub>r</sub> the matrix is an exchange of two coordinates with the indicated strength.')
equation(r'H_r^{\mathrm{lim}}(f,l)=\gamma_r(T_r^*l,T_rf),\qquad'
         r'(a,b)\longmapsto x_r(k)(b,a),\quad x_r(k)=\gamma_r\beta_r(k).',16)
heading('Which readings are covered?')
p('Take a bounded real nondecreasing function <i>F</i><sub>r</sub> on the spectral interval. Compare the two ports through its off-diagonal block. The symmetric and antisymmetric lines have eigenvalues <i>x</i> and −<i>x</i>. Subtracting their readings gives twice the transfer amplitude.')
equation(r'u_r(x)=\frac{F_r(x)-F_r(-x)}{2},\quad'
         r'C_r=[F_r(H_r^{\mathrm{lim}})]_{21}=V_{\kappa_r}M_{d_r},\quad d_r(k)=u_r(x_r(k)).',15.3)
p('Assume <i>d</i><sub>r</sub> &gt; 0 almost everywhere. This excludes an instrument blind to an entire set of positive measure. Examples include the original linear reading, a smooth increasing response and the sign. The proof only needs a bounded positive gain with a limit at zero as a function of <i>x</i>.')
p('The comparison of raw linear amplitudes corresponds to <i>F</i>(<i>x</i>) = <i>x</i>. Even terms have no effect on the off-diagonal block. The resulting classification constrains transfer only, leaving those even terms undetermined.')
heading('An operational candidate for separation')
p('Choose the labels <i>r</i> = 3/2 and 4/3. Test all finite products <i>W</i> of their two comparison blocks and adjoints, including the identity. Call a pair of nonzero profiles separated by these comparisons if')
equation(r'\langle l,W f\rangle=0\quad\mathrm{for\ every\ such}\ W.',17.3)
note('Experimental content',
     'The condition means orthogonality of the closed subspaces generated from the two inputs. It assumes a common scalar space, access to the reverse tests and composable amplitudes. Port correlations can be inferred by polarization. Their coherent reuse as maps is a stronger capability. No relative clock shifts are inserted between tests.',True)
end([('Scalar identification',mutual(6)),('Reversible multiplication',mark(3)),('Measured transfer',mutual(7))])


begin(8,'Theorem    /    The branch with residual attenuation','One varying gain connects every pair',
      'For either packet preparation, if one of the two gain functions varies on sets of positive measure, the two comparisons and their adjoints generate every bounded operator on the scalar space.')
heading('1    Both bare shifts are in the generated algebra')
p('Take the von Neumann algebra generated by the comparisons. Each multiplier by <i>d</i><sub>r</sub> has zero kernel and dense range. Uniqueness of polar decomposition puts the shift in the algebra, even in the absence of a bounded inverse for the multiplier.')
equation(r'V_{\kappa_r}=\mathrm{s}\!-\!\lim_{\epsilon\downarrow0}'
         r'C_r(C_r^* C_r+\epsilon I)^{-1/2},\qquad M_{d_r}=V_{\kappa_r}^* C_r.',16)
p('The ratio log(3/2)/log(4/3) is irrational by unique prime factorization. Their signed integer combinations are dense. Strong continuity gives every real frequency shift and hence multiplication by every translate of either gain.')
heading('2    One such gain generates all frequency sets')
p('Let <i>d</i> be a nonconstant gain. Subtract the right limit of <i>u</i> at zero to get <i>D</i>. Page 4 implies that β tends to zero in measure on unit intervals escaping to either end of the line. Boundedness then makes the integral of |<i>D</i>| on those intervals tend to zero.')
p('Average translated copies of <i>D</i> against a Gaussian. The resulting multiplication operator belongs to the algebra by weak integration. Its continuous multiplier <i>v</i> vanishes at both ends by the preceding estimate and the integrable Gaussian tail. It is nonzero. Indeed the Fourier transform of the Gaussian is nowhere zero, so a vanishing convolution would force the distribution <i>D</i> to vanish by testing on compact frequency sets.')
p('The rational translates of <i>v</i> separate points. Failure for two points would give a nonzero period by continuity, impossible for a nonzero function vanishing at infinity. The countable list of values thus defines an injective Borel map of the line into a sequence space. Its inverse on the image is Borel. Joint functional calculus now gives every bounded frequency multiplier.')
heading('3    There is no separated nonzero pair')
p('An operator commuting with all multipliers is itself a multiplier. Commutation with all shifts makes it constant. The bicommutant theorem gives the full operator algebra. Equivalently the closed span of the tested products applied to a nonzero input is a reducing subspace, hence the whole space. Some finite product has nonzero amplitude to any specified nonzero output.')
end([('Polar part',mark(21)),('Rational shifts',mark(7)),('Scalar spectrum',mark(8))])


begin(9,'Theorem    /    The branch with exact separation','A measurable line from two comparisons',
      'Suppose even one pair of nonzero profiles passes the finite-product test. Then both measured transfer blocks must be positive multiples of the polar shifts. This forces a support interpretation.')
p('By page 8 both gains must be constant almost everywhere. Conversely, in that case all products act up to nonzero factors by frequency shifts from the dense subgroup generated by the two marks. Their strong closure as a unitary group after normalization gives all shifts.')
heading('Recover the common spectrum')
p('Use the unitary Fourier transform with positive sign to write <i>f</i> and <i>l</i> as transforms of <i>g</i> and <i>h</i>. In the dual coordinate <i>z</i>, shifts by real <i>a</i> act by multiplication by exp(−<i>iaz</i>). Their algebra is the full multiplication algebra. For example, the two original characters already distinguish all real points, since their frequencies have irrational ratio.')
equation(r'S_r=\langle l,V_{\kappa_r} f\rangle=\int_{\mathbb{R}}e^{-i\kappa_r z}'
         r'\overline{h(z)}g(z)\,dz,\qquad r\in\mathbb{Q}_{>0}.',17)
p('Continuity of the matrix elements and uniqueness of the Fourier transform of the integrable product give three equivalent conditions.')
table([('Description','Zero condition'),
       ('Repeated comparison','All finite products, including the identity'),
       ('Arithmetic overlap','Every positive rational label, including one'),
       ('Joint spectrum','The two profiles have disjoint essential supports¹')],
      [163,U-163],right=[],row=24)
p('¹ Here “disjoint” means the nonzero sets are disjoint modulo null sets. No gap between closed supports is required. The spectral projections are precisely restrictions to measurable sets.',size=11.5,lead=14.5)
p('For example, the normalized indicators of [0,1] and [2,3] in this representation give a nonzero separated pair. Testing two individual numbers on a single pair would be insufficient. Products or an independent condition on all inputs are essential.')
note('What has emerged',
     'This argument starts with transition amplitudes alone and ends with a measurable notion of disjointness. Its physical interpretation as log position is still a hypothesis. Neither a distance in metres nor a causal order follows from the multiplication algebra.')
end([('Earlier overlap',mutual(7)),('Chart uniqueness',mutual(8)),('Position and current',second(11))])


begin(10,'Before the packet limit    /    A discrete check','The original arrows still mix',
      'On the original countable span, allow every rational label and its reverse. The weighted compressions alone generate all bounded operators there. Removing their weights gives a different spectrum.')
heading('Separate individual labels using the measured losses')
p('Work on the arrow span of page 2. All the polar permutations <i>S</i><sub>r</sub> belong to the von Neumann algebra of the <i>B</i><sub>r</sub>, since every weight is positive. Taking absolute values and conjugating by the permutations supplies the diagonal functions')
equation(r'q\longmapsto b(r,sq),\qquad r>1,\ s>0,\qquad r,s\in\mathbb{Q}.',16.5)
p('Suppose two distinct labels <i>q</i> and <i>uq</i>, with <i>u</i> &gt; 1, agree on every function. Set <i>r</i> = <i>u</i> and vary <i>s</i>. The sequence <i>b</i>(<i>u</i>,<i>u</i>ⁿ) is then constant, equal to <i>c</i> = <i>b</i>(<i>u</i>,1) &gt; 0. The common-source bound by the second mass gives')
equation(r'\mu_{u^{n+1}}\geq c^2\mu_{u^n},\qquad \mu_{u^n}\geq c^{2n}.',16.5)
p('But the window already forces the real variable 1/<i>x</i> to exceed or equal <i>u</i>ⁿ and the finite component to be divisible by the corresponding shell multiple. Thus')
equation(r'Z\mu_{u^n}\leq\sum_{m\geq\lfloor u^n\rfloor}\frac{1}{m L_m}'
         r'\leq C \exp(-c_0 u^n),\qquad c_0>0.',16.5)
p('The second inequality follows, for example, from the prime number theorem applied to log <i>L</i><sub>m</sub>. This contradicts the geometric lower bound. The diagonal family separates labels and is countable. Intersections of its level projections give each point projection. Conjugation and multiplication by permutations now give every matrix unit.')
p('Using all labels matters here. For example 3/2 and 4/3 alone preserve each coset of the rational subgroup generated by 2 and 3. In the discrete representation this leaves distinct invariant subspaces even with losses. The two shifts become sufficient on the continuous line by strong continuity.')
note('Order of operations',
     'The permutations alone have the regular representation of the discrete rational group. Their joint spectrum has Haar measure on the compact dual. Its characters continuous in log r form a set of measure zero. In particular the measurable real line on page 9 uses the scalar packet limit. It is not obtained by restricting these permutations to a nonzero continuous subspace.',True)
end([('Polar permutations',mark(3)),('Haar spectrum',mark(9)),('Height obstruction',mark(10)),('Second polar part',mark(21))])


begin(11,'A spectral construction    /    Recover the reversible part','A comparison from signed responses',
      'The sign of the compressed exchange has the required transfer block. It can be approximated by a signed combination of measured time responses on any fixed compact input band.')
p('Write <i>H</i> for the limiting two-port matrix of page 7. In each pair of fibers the eigenvectors are the symmetric and antisymmetric combinations. Their spectral signs differ by two regardless of the positive strength. There is no zero eigenspace. For the same ports,')
equation(r'[\mathrm{sgn}(H)]_{21}=V_{\kappa_r},\qquad'
         r'\mathrm{sgn}(H)=\mathrm{s}\!-\!\lim_{T\to\infty}\frac{2}{\pi}\int_0^T'
         r'\frac{\sin(tH)}{t}\,dt.',17)
p('The ordinary sine integral converges to π/2 at positive infinity. This follows by first inserting exp(−ε<i>t</i>), integrating to get the arctangent, then removing the damping using the uniform tail bound from integration by parts. Boundedness of the sine integrals and spectral calculus give the strong limit.')
heading('How much time is enough on a band?')
p('Let β<sub>*</sub> be the essential infimum of β<sub>r</sub> on the compact input band. The same integration by parts bounds the error at each positive spectral value <i>x</i>.')
equation(r'\left|1-\frac{2}{\pi}\int_0^T\frac{\sin(tx)}{t}\,dt\right|'
         r'\leq\frac{4}{\pi Tx}\leq\frac{4}{\pi T\gamma_r\beta_*},\qquad x\geq\gamma_r\beta_*>0.',16.2)
p('Consequently one can estimate any normalized matrix element of the desired shift with this absolute error, before accounting for quadrature and statistical errors. The sine response is the off-diagonal block of the unitary evolution multiplied by <i>i</i>. Signed data processing alone gives no deterministic implementation of the sign as a coherent gate.')
heading('Why a finite time cannot give uniform exactness')
p('The gain has values arbitrarily near zero on sets of positive measure by pages 4–5. At fixed <i>T</i> the integral tends to zero there. The error from unit gain therefore has essential supremum at least one. More generally an odd continuous response vanishes at zero, ruling out a positive constant gain across this spectrum.')
note('Two different times',
     'Here t is duration under the compressed exchange. The delay s on page 6 moves one input by modular evolution. Neither parameter has been independently calibrated as a spatial distance.')
end([('Compression order',mark(21)),('Measured correlations',mutual(7)),('Time and position',second(3))])


begin(12,'Finite calculation    /    Controlled compression','A cancellation seen on finite records',
      'Choose the ratio 2. Group height labels in dyadic intervals indexed by j and use the normalized positive packet on each interval. The outgoing tag shifts each interval up by one.')
p('Use separate input and output lists of the same length. The matrix has one entry per matched pair because the shifted bins do not overlap. In [2<super>j</super>, 2<super>j+1</super>) normalize the coefficients proportional to the square root of max(<i>q</i>,1/<i>q</i>). The table gives the positive gains with the overall rate removed.')
table([('Height L','j = −3','j = −2','j = −1','j = 0','j = 1')]+
      [(a['height'],)+tuple(f'{float(x):.6f}' for x in list(a.values())[1:]) for a in read_table('bands')],
      [78,84,84,84,84,U-414],row=21)
p('At height 96 use the bins −2 and −3 in this order. Send their equal positive superposition, and test the equal difference in the two matched output bins. Let <i>b</i>₁ and <i>b</i>₂ denote the corresponding gains. In time <i>v</i> = γ<sub>2</sub><i>t</i>, the sine response is')
equation(r'R(v)=\frac{\sin(vb_1)-\sin(vb_2)}{2},\qquad R^\prime(0)=0.087476636\ldots',16.4)
p('The sign has matrix element exactly zero, since it sends both bins with unit gain. The middle two columns compare one evolution with the integral on page 11 through that time.')
table([('Scaled time','Sine response','Signed integral','Error bound')]+
      [(a['scaled_time'],f"{float(a['raw']): .6f}",f"{float(a['sign_approx']): .6f}",f"{float(a['bound']):.6f}") for a in read_table('response')[::2]],
      [113,130,130,U-373],row=21)
p('The window integrals use exact rational shell boundaries and rounded logarithms through 1/<i>x</i> = 64. The omitted unnormalized state mass is bounded by the sum of 1/(<i>m L</i><sub>m</sub>) from 64 onward. Six values were checked against independent fixed-point sums.')
p('For any fixed finite mesh of bounded intervals with matched output intervals, eventually all gains are positive by page 3. Taking the matrix sign after binning gives the exact bin identification. Refining the mesh and expanding the band approximate the overlap by density of step functions. The numerical cancellation above tests only one label.')
end([('Height packets',em(5)),('Original source law',front(2)),('Scalar overlap',mutual(7))])


begin(13,'Precision    /    Single labels','The price of resolving a weak step',
      'The raw coupling can be tiny for a rational ratio close to one. The time needed for a single tag depends on the height of that ratio as well as its real value.')
table([('Ratio r','Height','Tag rate γ','1 / γ','Scaled rate')]+
      [(a['label'],a['height'],f"{float(a['rate']):.5g}",f"{float(a['reciprocal']):.5g}",f"{float(a['scaled']):.6g}") for a in read_table('rates') if a['label']!='3'],
      [90,68,121,102,U-381],row=19.8)
p('The rates use the trace and state shell sums with upper and lower rational bounds. They are amplitudes per unit exchange time before input attenuation. The last column multiplies the rate by height to the power 11/2.')
heading('Asymptotics with 1 < r ≤ a fixed constant')
p('Let <i>r</i> = <i>A/B</i> be reduced with height <i>H</i> = <i>A</i>. Then <i>B</i> is comparable to <i>H</i>. On this ratio range, the single-source masses for the state and trace are comparable to the inverse denominator. The common-source estimate gives the state bound. Its lower strip lies away from zero, so the trace has the same lower order, and its upper bound follows from integrality.')
equation(r'h_r\asymp H^{-1},\qquad h_{r^2},\mu_{r^2}\asymp H^{-2},\qquad'
         r'\gamma_r\asymp H^{-11/2}.',16)
p('In one evolution of the compressed matrix the transfer norm is at most <i>t</i>γ<sub>r</sub> for positive time. Fixed contrast on this route needs time at least of order <i>H</i><super>11/2</super>.')
p('On fixed compact bands the common-source estimate gives <i>b</i> ≥ <i>c/H</i>. Heat packets retain unit unweighted overlap in the limit. Height packets retain at least order <i>H</i><super>−2</super> by restricting input height to <i>L/H</i>, since all such translated labels fit and the weight ratio stays bounded below. The sign integral thus suffices at fixed accuracy with times of order <i>H</i><super>13/2</super> and <i>H</i><super>17/2</super> respectively.')
p('These are duration estimates for specified comparisons. The costs of state preparation, estimation, coherent control and arithmetic tensor height have not been bounded by these powers.',size=11.8,lead=14.6)
end([('Trace weights',front(2)),('Common-source strip',mark(5)),('Lower bound',mark(6)),('Heat shifts',mark(13))])


begin(14,'Precision    /    Repeated labels','Can two stronger steps replace a weak one?',
      'For an ideal reversible comparison, yes. The approximation can be arranged so the intermediate frequencies stay in a fixed enlargement of the original band.')
p('Let α = κ<sub>3/2</sub> and β = κ<sub>4/3</sub>. Both are positive. Use <i>m</i> steps up by α and <i>n</i> steps down by β. Irrationality makes the positive orbit of α modulo β dense. Taking arbitrarily large <i>m</i> lets us choose nonnegative <i>n</i> to approximate any prescribed shift <i>a</i>.')
equation(r'a^\prime=m\alpha-n\beta,\qquad'
         r'\|V_a f-V_{a^\prime} f\|_2\leq |a-a^\prime|\,\|f^\prime\|_2\qquad(f\in H^1).',16.3)
p('The estimate follows by integrating the weak derivative. It cannot hold uniformly over the entire unit ball of square-integrable functions. Different shifts are distance two in operator norm.')
heading('Stay in the same range while alternating the steps')
p('If the running sum is nonpositive, step up. Otherwise step down. While both moves remain the sum stays between −β and α. After either supply runs out, it moves monotonically to the endpoint. The table minimizes the absolute frequency error for target 257/256 over the indicated budgets of this form.')
table([('Max steps','Up','Down','Used','Error','Peak |shift|')]+
      [(a['budget'],a['up'],a['down'],a['length'],f"{float(a['frequency_error']):.6g}",a['max_prefix']) for a in read_table('words') if int(a['budget']) in (32,64,128,4096,8192,16384)],
      [79,62,68,68,112,U-389],row=20)
heading('Track the error of each comparison')
p('For <i>N</i> steps approximate each polar shift on the enlarged band to error ε/<i>N</i>. For a contractive approximation, clip the positive gain of the truncated sine integral to [0,1] by spectral calculus. This can only reduce its pointwise error. The shifted support is unchanged or smaller. A telescoping sum bounds the accumulated error by ε.')
p('At fixed labels and band, page 11 gives a sufficient sum of cutoff times of order <i>N</i>²/ε. Clipping and coherent composition require additional operations. The table alone establishes no advantage in total physical resources.')
end([('Marked shifts',mark(7)),('Real topology',mark(8)),('Finite measurement issue',mutual(17))])


begin(15,'Equivalent test    /    Resolution and stability','Do the two directions balance?',
      'Exchange the input and output ports and send the same normalized profile both ways. Equal total squared transfers for every input give a position-free test of the required normalization.')
equation(r'\|C_r f\|^2-\|C_r^* f\|^2=\int |f(k)|^2'
         r'\left[d_r(k)^2-d_r(k-\kappa_r)^2\right]dk.',16.5)
p('After a common scaling to contractions these are differences of success probabilities. Equality on all inputs is normality of the transfer block. It makes the positive gain periodic. The convergence in measure at infinity on page 8 forces a periodic gain to be constant. The converse is immediate. Applied to both labels this test is equivalent to existence of a separated nonzero pair.')
heading('Reversibility alone fails this test')
p('On the original span take the same identity arrow in either port. The squared norms for the original transfer block are')
equation(r'\|\gamma_r B_r e_1\|^2=\gamma_r^2\mu_r,\qquad'
         r'\|\gamma_r B_r^* e_1\|^2=\gamma_r^2\mu_{1/r}=\gamma_r^2\mu_r/r.',16.2)
p('At doubling the forward coefficient is twice the reverse one. Reversing a transition interchanges its endpoints. It does not guarantee equal transfer with the starting arrow held fixed. On the continuous sector the raw gain also fails by positivity and decay.')
heading('Exact separation is unstable')
p('Take the odd response given on positive <i>x</i> by 1 − δ/(1 + <i>x</i>), with 0 &lt; δ &lt; 1. It differs from sign by at most δ, yet the gain varies and page 8 applies. For products of length <i>N</i> the change is at most <i>N</i>δ. The algebra can change completely while every fixed finite product changes little.')
p('As a finite check, use the cyclic shift on 17 labels with gains 1 − δ(2 − cos(2π<i>j</i>/17))/3. For δ &gt; 0 the translates separate all sites, giving all matrix units. A constant input transfers to the first Fourier mode with absolute amplitude δ/6.')
table([('δ','Algebra dimension','Operator change','Amplitude')]+
      [(a['delta'],a['algebra_dim'],f"{float(a['operator_error']):.4g}",'0' if float(a['delta'])==0 else f"{float(a['amplitude']):.4g}") for a in read_table('stability') if a['delta']!='1e-06'],
      [73,164,137,U-374],row=19.5)
end([('Adjoint and source',mark(6)),('Measured exchange',front(2)),('Precision issue',mutual(17))])


begin(16,'Physical interpretation    /    A counterexample','Disjoint smears can overlap at every step',
      'To test a claim about physical support, allow the scalar current realizations already used in the program. The same clock and the same local mixing can coexist with a different assignment of support.')
p('Take physical log smears <i>g</i>(<i>z</i>) = sin²(π<i>z</i>) on [0,1], zero elsewhere, and <i>h</i>(<i>z</i>) = <i>g</i>(<i>z</i> − 2). Send them to the two marked representations using the same real unitary, with λ &gt; 1/2. With the positive Fourier convention its multiplier is shown on the right.')
equation(r'(U_\lambda g)(z)=-g(z)+2\lambda\int_0^\infty e^{-\lambda t}g(z+t)\,dt,'
         r'\qquad m_\lambda(k)=\frac{\lambda-ik}{\lambda+ik}.',16)
p('This commutes with modular dilations and preserves upper endpoints for this pair. It extends both marked smears toward smaller positions. Put')
equation(r'F(w)=\int_0^1 e^{wz}g(z)\,dz=\frac{2\pi^2(e^w-1)}{w(w^2+4\pi^2)},'
         r'\qquad B=2\lambda e^{-2\lambda}F(-\lambda)>0.',15.6)
p('For <i>z</i> ≤ 1 we have <i>U</i><sub>λ</sub><i>h</i> = <i>B</i> exp(λ<i>z</i>). Changing order in the integral for <i>U</i><sub>λ</sub><i>g</i> gives, for <i>k</i> = κ<sub>r</sub>,')
equation(r'S_r=\int e^{-ikz}\overline{U_\lambda h(z)}\,U_\lambda g(z)\,dz'
         r'=B\,\frac{ik}{2\lambda-ik}\,F(\lambda-ik).',16.8)
p('The identity coefficient vanishes. Every other real frequency gives a nonzero result because |exp(λ − <i>ik</i>)| &gt; 1. The rational-frequency conclusion holds also for smooth compact smears¹.')
table([('Label','1','3/2','4/3','2','257/256'),
       ('|S| at λ = 1',)+tuple(f"{float(a['absolute_overlap']):.6g}" for a in read_table('chart') if a['lambda']=='1.0')],
      [86,39,97,94,87,U-403],row=22)
p('¹ For smooth tests it suffices to retain the countable rational frequencies. Convolve both inputs with a smooth nonnegative compact mollifier of integral one. Its transform under scaling is entire in the scale and equals one at zero. Exclude the countable union of discrete zero sets for the required complex arguments and keep supports separated.',size=11.4,lead=14.3)
p('<b>What stays fixed?</b> A pointwise rotation of two identical current channels commutes with this common phase. Transporting the entire abstract experiment preserves independence and every joint probability, while it changes which physical preparations are assigned to the same records. The calculation instead holds the physical smears fixed and compares their marked coefficients under the two assignments. The phase is not a symmetry of each marked shift.')
end([('Allowed phase',second(14)),('Transported experiment',mutual(10)),('Local mixer',mutual(11)),('Earlier pair',mutual(12))])


begin(17,'Converse    /    How much independent locality would suffice?','One contact with two modular frequencies',
      'One combined amplitude would suffice if it were local on every disjoint pair of physical smears. This condition does not require repeated comparisons or a prior spatial translation generator.')
p('Allow separate real unitaries <i>U</i><sub>A</sub>, <i>U</i><sub>B</sub> from physical to marked log smears, commuting with the common dilation clock. In frequency these are phases <i>m</i><sub>A</sub>, <i>m</i><sub>B</sub> with <i>m</i>(−<i>k</i>) equal to the conjugate of <i>m</i>(<i>k</i>). Use the transfer blocks of page 7 in the single comparison')
equation(r'K=c_1 C_{3/2}+c_2 C_{4/3},\qquad c_1 c_2\ne0.',17)
p('<b>Extra premise.</b> Suppose the matrix element of <i>U</i><sub>B</sub>*<i>K U</i><sub>A</sub> vanishes for every pair of real smooth compact physical smears with disjoint supports. For the raw reading, a coherent superposition of the two selected tags gives this form up to scale. We show why that raw reading cannot have this locality.')
heading('Resolve the two contributions')
p('Dilate both inputs together. Their supports remain disjoint, so the same sum stays zero. Each term acquires its own character exp(−<i>ita</i>) under the common log shift <i>t</i>, with <i>a</i> = κ<sub>r</sub>. Two simultaneous shifts suffice. At <i>t</i> = 0 and <i>t</i> = 2π²/log(9/8) the relative phases are +1 and −1. A half sum and difference after undoing the common phase recover each weighted term. If both measured magnitudes are at most ε, so is each weighted term. In particular exact zeros separate.')
p('It follows that each physical block preserves every measurable support. Extend by complex linearity, approximate disjoint inputs by compact restrictions and use smooth tests in disjoint neighborhoods. Commutation with all support projections makes the block a multiplier. Its character under log shifts fixes that multiplier up to a constant, since division by exp(−<i>iaz</i>) gives a translation-invariant function.')
equation(r'U_B^* C_r U_A=M_{b_a e^{-iaz}}\quad\Longrightarrow\quad d_r(k)=|b_a|,\qquad'
         r'm_A(k)=\eta_a m_B(k+a),\quad |\eta_a|=1.',15)
heading('Recover the missing directions from reality')
p('Replace <i>k</i> by −<i>k</i> and conjugate. This gives the same relation with −<i>a</i> and the conjugate phase. Thus <i>m</i><sub>B</sub> has constant phase ratios at increments 2<i>a</i> for both labels. They generate a dense subgroup. Its character is continuous by local square-mean continuity of translations, hence extends to exp(<i>ict</i>). Dividing <i>m</i><sub>B</sub> by exp(<i>ick</i>) leaves a constant. The same slope holds for <i>m</i><sub>A</sub>. Reality leaves only signs.')
p('The common log shift preserves disjointness, proving all the desired zeros. One frequency alone permits the same nonlinear periodic phase exp(<i>i</i> sin(2π<i>k</i>/<i>a</i>)) on both scalar lines. It commutes with that shift yet need not preserve disjointness, by the earlier all-label criterion.')
end([('All-label criterion',mutual(8)),('Phase class',second(14)),('Modular isolation',front(2)),('Local mixer',mutual(11))])


begin(18,'Conclusion    /    What the arithmetic interaction determines','Where a physical principle is still needed',
      'The present arithmetic data give a candidate for coincidence. They do not require that physical matter use it. The difference can be expressed as a test of the exchange itself.')
heading('A chain of equivalent arithmetic conditions')
p('Use the scalar limits and comparison class of pages 3 and 7. Hold the common modular origin fixed. The following conditions are equivalent.')
for i,(line1,line2) in enumerate([
    ('One pair remains separated','No finite product, including reverses, connects that nonzero pair.'),
    ('Both directions balance on every input','For each label the two total squared transfers always agree.'),
    ('Both gains are positive constants','Each transfer is the polar shift up to a positive scalar.')]):
    bar(M,y,U,51,pale if i!=1 else faint)
    text(M+13,y+31,str(i+1),'SerB',20,teal)
    text(M+43,y+19,line1,'SB',10.2)
    text(M+43,y+37,line2,'Sans',9.4,grey)
    y+=56
y+=5
p('When these hold, the comparisons single out a common measurable support algebra. A pair is separated by them precisely when its arithmetic overlaps vanish at every rational modular frequency. This statement uses no initial position operator.')
heading('Two distinct gaps in the physical argument')
p('<b>Which measurement?</b> The original transfer fails balance. Spectral sign restores it, with a controlled approximation on compact bands. Access to a spectral function of the compressed exchange and coherent repeated use are extra capabilities. The original matter pulse has not been shown to implement them autonomously.')
p('<b>Which preparations?</b> Even perfect arithmetic balance still permits the common phase of page 16. Physical locality of one coherent sum of the two comparisons on all inputs would close this gap in the scalar model. Independence of preparation and locality of a different interaction do not do so.')
note('Next physical test',
     'Can the matter dynamics distinguish an interaction that only compares records at the same event from one that actually propagates a signal, using measured causal response alone? Such a criterion must explain why signed transfers qualify and why the common change of chart fails. No spatial radius or physical Bekenstein bound follows yet.',True)
end([('Previous question',mutual(18)),('Scalar support',mutual(8)),('Second cut',second(18)),('Common origin',origin(3))])

c.save()
with fitz.open(tmp/'body.pdf') as pdf:
    for pg,rect,data in formulas:
        with fitz.open(stream=data,filetype='pdf') as src:
            pdf[pg].show_pdf_page(rect,src,0)
    pdf.save('coincidence.pdf',garbage=4,deflate=True,use_objstms=1)
with fitz.open('coincidence.pdf') as pdf:
    for pg in pdf:
        assert len(pg.get_links())>=3 and '\ufffd' not in pg.get_text()
        assert all(ch[1] for span in pg.get_texttrace() for ch in span['chars']),pg.number+1
scratch.cleanup()
