from pathlib import Path
import csv, tempfile
scratch=tempfile.TemporaryDirectory(prefix='atg-causal-contact-')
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
c.setTitle("Contact or propagation?")
c.setAuthor("Adelic ATG · black hole information")
c.setSubject('Causal response, modular recurrence and a test for ordered records')
M=48; R=W-M; U=R-M
ink='#142D42'; teal='#096B63'; orange='#97411F'; grey='#435E70';line='#C9DAD9';pale='#EDF6F4';faint='#F5F7F9';light='#F9EFE8'
formulas=[]
revision='0fffedbabfb832703003f30159eb79f4eb0bbec3'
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
    text(R,36,'CAUSAL RESPONSE    /   %02d  OF  20'%i,'SB',8.1,grey,'right')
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
    text(M,807,'Adelic ATG   /   Contact or propagation?','Sans',8.1,grey)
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

coin=lambda pg:note_link('coincidence',pg)
modular=lambda pg:note_link('modular',pg)

begin(1,'Result    /    Direct coupling and the location of an event','Contact or propagation?',
      'Can the response to an intervention tell us that two records were compared at a single physical event? The arithmetic dynamics give a direct coupling test. A single clock still leaves an ambiguity.')
note('The main distinction',
     'A record can influence another through one term of a generator. A second question is where the two operations occurred. A signal can follow a light ray between different events with no change in the one null coordinate being measured.')
heading('A signal using the original arithmetic exchange')
p('Use two independently chosen signs and a binary receiver. Compare its probabilities for equal and opposite signs. With the exchange included in the logarithm of a modular state, each arm can serve as receiver. At modular time 0.03, the following bounds use units of one part in ten million and the coupling on page 2.')
table([('Receiver','Direct absolute contrast','Pairwise upper bound'),
       ('Arm 1','> 1.09','< 0.328'),
       ('Arm 2','> 6.42','< 0.463'),
       ('Arm 3','> 1.00','< 0.925')],[106,202,U-308],row=23)
p('These compare probabilities in specified experiments at the same interaction norm budget. Each direct contrast has a nonzero linear term. Even the original position measurement, which responds quadratically, sees a signal at arbitrarily small positive times.')
heading('How far can causal response take us?')
p('<b>Pages 2-7.</b> The interacting arithmetic clock is recurrent. For a large class of preparations, a response silent on an open interval remains silent forever. A uniform bound on arithmetic depth change coexists with prompt signalling.')
p('<b>Pages 8-12.</b> Erase the sender and all but one arm. An actual reply survives through that arm. It would certify coincidence for persistent point records under a closed causal order. One null coordinate still permits propagation.')
p('<b>Pages 13-19.</b> On the continuous scalar sector we search for an ordered division of the records using two directions of measured response. For a specified class of transfers the only nontrivial solutions give a common family of cuts. The original weighted transfer has no such division. The reversible comparison does.')
end([('Previous question',coin(18)),('Original exchange',front(2)),('Continuous profiles',mark(21)),('Two clocks',second(4))])


begin(2,'Arithmetic model    /    Which clock is tested?','Put the exchange inside modular time',
      'The product modular flow acts separately on the three arms. To test a clock with interactions, perturb the logarithm of its density by the actual exchange. This specifies a family of states.')
p('Let τ be the normalized trace of the arithmetic window. For real coordinate <i>x</i> in (0,1] use the shell <i>m</i> = floor(1/<i>x</i>) and require the integral finite component to be divisible by <i>L</i><sub>m</sub> = lcm(1,...,<i>m</i>). The trace is normalized Haar measure and ψ has relative density proportional to 1/<i>x</i>. Both laws first take the identity coefficient. The arrow <i>w</i><sub>q</sub> multiplies both coordinates by <i>q</i> where the source and endpoint are in the window. Its range projection is <i>P</i><sub>1/q</sub>. Denote the source masses by')
equation(r'P_q=w_q^*w_q,\quad h_q=\tau(P_q),\quad\mu_q=\psi(P_q),'
         r'\qquad \mu_{1/q}=\mu_q/q.',16)
p('Use the product trace Tr and the preparation ρ = ψ on arms one and three with τ on arm two. Let <i>R</i><sub>j</sub> = −log <i>x</i><sub>j</sub>. Up to a scalar the log density of ρ is <i>K</i><sub>0</sub> below. All sums are over reduced positive rationals greater than one.')
equation(r'K_0=R_1+R_3,\qquad J_q=w_q\otimes w_q\otimes w_{1/q^2},\qquad'
         r'G=\sum_{q>1} h_q^2h_{q^2}(J_q+J_q^*).',15.5)
equation(r'K_g=K_0+gG,\qquad D_g=\frac{e^{K_g}}{\mathrm{Tr}(e^{K_g})},\qquad'
         r'\alpha_t^g(A)=D_g^{it} A D_g^{-it}.',16.5)
p('The trace weights λ<sub>q</sub> = <i>h</i><sub>q</sub>²<i>h</i><sub>q²</sub> are summable, with 2Σ λ<sub>q</sub> &lt; 0.027. The density exists for every real <i>g</i> by page 7. Thus this is the Tomita-Takesaki flow of a faithful normal state in a finite algebra. In the interaction picture the unperturbed flow sends <i>J</i><sub>q</sub> to exp(<i>it</i> log <i>q</i>)<i>J</i><sub>q</sub>. The change of <i>K</i><sub>0</sub> along this joint step is log <i>q</i>.')
heading('What a response means')
p('Prepare independent inputs, intervene before time zero, and compare the probability of a later binary effect under the same evolution. The state defining the clock stays fixed across trials. The probe state can differ from it. At <i>g</i> = 0 no such one-arm test can signal to another arm.')
note('Choice of model',
     'The calculations use g = 1 unless stated. Neither the perturbed clock nor its coupling is forced by the original product state. This is a test using a time-independent modular flow, without a switching schedule. Its parameter is dimensionless.',True)
end([('Window law',em(4)),('Exchange weights',front(2)),('Norm certificate',front(7)),('Modular time',em(2))])


begin(3,'Intervention    /    Three records and one binary effect','A direct test with two independent senders',
      'Each sender chooses a sign. A receiver compares equal signs against opposite signs. This cancels a first-order influence that can depend on only one of the two senders.')
p('Fix <i>b</i> = 3/2. On arms 1, 2, 3 use positive labels <i>r</i> = <i>b</i>, <i>b</i>, <i>b</i>² respectively. On each sender set <i>w</i> = <i>w</i><sub>r</sub> and choose the part of the source outside the range. In state ω on that arm write')
equation(r'E=P_r(1-P_{1/r}),\quad e=\omega(E),\quad c=3/5,\quad d=4/5,\qquad'
         r'L_\pm=(cI\pm d w)E.',15.5)
p('Apply the channel with Kraus operators <i>L</i><sub>±</sub> and 1 − <i>E</i>. The two output pieces of <i>L</i><sub>±</sub> are orthogonal, so its initial projection is <i>E</i>. There is no selected outcome. The resulting state has expectations ±<i>cd e</i> on <i>w</i> and its adjoint. All other nonidentity bare label expectations vanish by degree. The norm of the difference of the two states is at most 4<i>cd e</i> by the two cross terms.')
heading('Interchange the roles of the three arms')
p('On receiver <i>j</i> use the positive-label effect <i>A</i><sub>j</sub> = (1 + Im <i>w</i>)/2. Keep the original ψ on receivers 1 and 3. For receiver 2 first move the tracial source along <i>w</i> with Kraus operators <i>w</i> and 1 − <i>P</i><sub>r</sub>. This gives trace density 1 − <i>P</i><sub>r</sub> + <i>P</i><sub>1/r</sub>. Write ν<sub>j</sub> for the resulting receiver law and <i>a</i>, <i>k</i> for the two senders.')
equation(r'F_j(t)=\frac{p_{++}(t)+p_{--}(t)-p_{+-}(t)-p_{-+}(t)}{2},'
         r'\qquad p_{uv}(t)=\omega_{uv}(\alpha_t^g(A_j)).',15)
p('The signed input functional is half the tensor product of the two state differences and the unchanged receiver state. Its derivative test at zero only sees the <i>b</i> harmonic. Taking the commutator with the effect gives')
equation(r'F_j^\prime(0)=g\,\lambda_b(cd)^2e_a e_k\,\nu_j(P_{r_j}-P_{1/r_j}).',17)
p('Indeed each of <i>w</i> and its adjoint contributes the same signed projection difference divided by four in the expected commutator multiplied by <i>i</i>. The sender differences give 2<i>cd e</i> each. The three receiver differences are μ<sub>b</sub>/3, −2<i>e</i><sub>2</sub> and 5μ<sub>b²</sub>/9 respectively. The reversed third arrow in the interaction leaves this last sign positive.')
heading('Why the mixed contrast certifies individual influence')
p('If changing one sender never mattered at either fixed choice of the other sign, the four probabilities would cancel in pairs. A nonzero contrast therefore certifies that each sender can influence the receiver at some fixed setting of its partner. The partner can be held steady during each two-trial comparison. Combining results uses classical arithmetic after measurement.')
p('The channels use coherent superpositions within a single arm. Their implementation and the phase convention of the receiver are choices. No entangled input or communication between the two senders is used.')
end([('Shift channels',front(5)),('Ordered weights',em(4)),('Earlier two-body experiment',mutual(3))])


begin(4,'Intervention    /    A finite time certificate','What a pairwise relay cannot reproduce',
      'A nonzero derivative of the mixed contrast witnesses a term acting on all three arms. A short but finite test separates the models if their total interaction strengths are bounded.')
p('Keep the probes of page 3. Let a competing motion have arbitrary one-arm free clocks and a possibly time-dependent interaction of norm at most <i>M</i> = 0.027, given by a sum of terms on at most two arms. In the first commutator, a term missing the receiver commutes with the effect. A term touching the receiver misses a sender, whose state difference kills it. This reasoning also permits independent auxiliary systems if no term touches all three arms and the free motion keeps their roles separate.')
heading('A common bound for the uncomputed terms')
p('Subtract the constant half of the effect. Its remaining norm is at most 1/2. Each commutator in the interaction picture costs at most 2<i>M</i>. With <i>z</i> = 2<i>Mt</i> &lt; 3 the contrast beyond order one in the interaction is bounded by')
equation(r'B_j(t)=(2cd)^2 e_a e_k\,\frac{z^2}{2(1-z/3)}'
         r'\quad\mathrm{since}\quad\sum_{n\geq2}\frac{z^n}{n!}\leq\frac{z^2}{2(1-z/3)}.',15.6)
p('For the full exchange at <i>g</i> = 1 put ω = log <i>b</i> and <i>L</i><sub>j</sub> = <i>F</i><sub>j</sub>′(0). The first interaction term is <i>L</i><sub>j</sub> times the integral from 0 to <i>t</i> of cos(ω(<i>s</i> + <i>t</i>)), cos(ω<i>s</i>) or cos(ω(<i>s</i> − 2<i>t</i>)), in receiver order. The offset comes from the free motion of the effect. Each integral is at least <i>t</i>(1 − 2ω²<i>t</i>²).')
table([('Arm','Source e','Signed slope','Relay cap','Signal floor')]+
      [(a['arm'],f"{float(a['cell_mass']):.6f}",f"{float(a['slope_signed']):.6g}",f"{float(a['cap']):.6g}",f"{float(a['lower_abs']):.6g}") for a in read_table('receivers')],
      [53,85,125,110,U-373],row=22)
p('Values at <i>t</i> = 0.03 are rounded. The floor subtracts the error from the absolute first term. The page 1 inequalities use rational bounds on the shell sums through depth 64, the earlier tail estimates and ω &lt; 0.406.')
note('What the comparison excludes',
     'The derivative vanishes for every fixed bounded pairwise relay. The finite gap also uses the strength budget. Unbounded couplings, interventions that change the generator and different initial encodings lie outside this comparison. No physical distance has entered it.',True)
end([('Integral enclosures',front(9)),('Interaction norm',front(7)),('Filtered effects',mutual(4))])


begin(5,'Independent check    /    The original position detector','A signal without reading a phase',
      'The original arm-one threshold works with a single sender. Its first derivative vanishes even for the direct interaction. The order of one response can depend on which observable is measured.')
p('Use <i>A</i> = <i>P</i><sub>2</sub> = 1 on <i>x</i><sub>1</sub> ≤ 1/2 and zero elsewhere. On arm two send with <i>w</i><sub>b</sub>, or on arm three with <i>w</i><sub>b²</sub>. For the chosen arrow use the two Kraus operators <i>w</i> and 1 − <i>w</i>*<i>w</i>. Compare with no intervention in the product law, and call the probability change Δ<sub>j</sub>.')
p('For an input ψ, ν, η define <i>p</i><sub>q</sub> = ν(<i>P</i><sub>q</sub>), <i>z</i><sub>q</sub> = η(<i>P</i><sub>q²</sub>) and <i>k</i><sub>q</sub> = ψ(<i>P</i><sub>q</sub> 1{<i>x</i> ≤ 1/2 &lt; <i>qx</i>}). Write δ<sub>j</sub> for changed minus initial. At <i>g</i> = 1 the second interaction term in Δ<sub>j</sub> is')
equation(r't^2\sum_{q>1}\lambda_q^2 k_q\,\delta_j(q^{-1}p_{1/q} z_q-p_q z_{1/q})'
         r'\ \mathrm{sinc}^2(t\log(q)/2),\qquad \mathrm{sinc}(v)=\sin(v)/v.',15)
p('Only opposite steps survive the diagonal states. The forward crossing removes mass, and the reverse adds it with factor 1/<i>q</i> from the first arm. The squared time integral of exp(<i>is</i> log <i>q</i>) supplies the new sinc factor. Equivalently integrate the cosine of the time difference over the square.')
heading('Control the infinite sum and higher orders')
p('Without the time factor the <i>b</i> terms for Δ<sub>2</sub> and −Δ<sub>3</sub> exceed 1.9926 and 3.7756 in units of 10<super>−7</super>. The other absolute contributions sum to at most <i>d</i> × 3.83 × 10<super>−9</super>, with <i>d</i> = 1 or 9/4. The shell checks reproduce these bounds. Put <i>E</i> = 5.2 × 10<super>−7</super> &gt; ρ(<i>G</i>²). The higher orders are bounded by')
equation(r'(2+d) E\sum_{n\geq 3}\frac{2^n M^{n-2}t^n}{n!}'
         r'\leq (2+d)E\frac{4Mt^3}{3(1-Mt/2)}\qquad(Mt<2).',16)
p('The changed state is bounded by (1 + <i>d</i>)ρ. Apply Cauchy-Schwarz to the two outside interaction factors of each word, bounding interior factors by norm. The free clock preserves ρ. An end projection may be moved across the state because it centralizes both inputs.')
table([('Modular time','Lower bound for Δ₂','Lower bound for −Δ₃')]+
      [(a['time'],f"{float(a['lower2']):.6g}",f"{float(a['lower_minus3']):.6g}") for a in read_table('position') if a['time'] in ('0.1','0.5','1')],
      [126,176,U-302],row=19)
note('At t = 1',
     'The resulting contrasts satisfy Δ<sub>2</sub> &gt; 1.35 × 10<super>−7</super> and Δ<sub>3</sub> &lt; −2.82 × 10<super>−7</super>. Both start at order two in time. These are binary probabilities with the unused records discarded.')
end([('Original receiver',front(5)),('Crossing law',front(6)),('Norm estimates',front(7)),('Shell arithmetic',front(9))])


begin(6,'The interacting flow    /    A constraint at every time','Prompt influence with little displacement',
      'A signal can be immediate in the internal modular parameter even when the arithmetic coordinate has limited room to move. This follows from a conserved combination of depths.')
p('Each joint step changes the three depths by (−1, −1, 2) log <i>q</i>. In particular <i>K</i><sub>0</sub> + <i>R</i><sub>1</sub> = 2<i>R</i><sub>1</sub> + <i>R</i><sub>3</sub> is unchanged. Its spectral projections commute with the full generator. Since <i>K</i><sub>g</sub> is conserved, subtracting it gives conservation of <i>R</i><sub>1</sub> − <i>gG</i>. Hence')
equation(r'\alpha_t^g(R_1)-R_1=g(\alpha_t^g(G)-G),\qquad'
         r'\|\alpha_t^g(R_1)-R_1\|\leq 2|g|\,\|G\|<0.054|g|\quad(g\ne0).',15.2)
p('The identity holds first on bounded spectral sectors of the conserved nonnegative sum, then as a bounded difference on the full domain by exhaustion. In a diagonal preparation one may compare the initial and final depths using the initial position law. The mean square change is the expectation of the squared operator difference because the initial density commutes with depth. This bounds the root mean square by the same constant, without forbidding rare large jumps.')
heading('Why the original three-arm clock returns')
p('For a triple of records only finitely many joint labels are available almost surely. A reduced denominator must divide both first and second finite components. At sufficiently large primes this has probability 1/<i>p</i>² conditional on the real positions. Only finitely many such primes occur and their valuations are finite. The real coordinates then bound the numerators.')
p('Order each finite orbit starting at its smallest rational multiplier. The possible relative label lists <i>D</i> are countable. On a list the unperturbed log density is a scalar depending on the base plus the diagonal of log <i>r</i> for <i>r</i> in <i>D</i>. The exchange is the constant matrix of the weights at the ratios between sites. The base scalar cancels in the unitary')
equation(r'U_g(t)=e^{itK_g}e^{-itK_0}.',17)
p('Thus on each list this unitary is a finite sum of frequencies. The lists are measurable by the countable source tests. Their invariant projections sum to one. Keeping finitely many lists approximates the unitary uniformly in time in trace square norm, with error bounded by the square root of the omitted trace. This proves almost periodicity of the cocycle in that norm.')
note('Arithmetic reach',
     'At g = 1 the probability of a depth change at least log 2 in absolute value is below 0.0061 by the second moment bound, including at late times. A change in a detector probability can have a much smaller scale. The bound concerns the window variable only.')
end([('Conserved depths',front(3)),('Finite orbits',contact(13)),('Original clock',em(4))])


begin(7,'Structural obstruction    /    Recurrence and analyticity','No waiting interval on the original records',
      'Two separate properties matter. Recurrence prevents a strictly nested future under this clock. Analyticity prevents a nonzero response from having an exactly silent initial interval.')
heading('Recurrence on the full algebra')
p('The free flow on any finite sum of independent rational arrows with diagonal coefficients has only finitely many frequencies. Such sums are dense in trace square norm. To approximate the interacting orbit of a bounded observable, first make this truncation, then conjugate it by the finite-list approximation of page 6. The latter is a contraction and its two errors in square norm cost at most twice the truncated observable norm times the cocycle error.')
p('Every orbit is therefore almost periodic in trace square norm. On a countable dense family choose simultaneous returns <i>t</i><sub>n</sub> tending to positive infinity by recurrence of finite lists of phases. The maps are trace isometries, so the returns work for every bounded observable. If a von Neumann subalgebra is carried into itself for all positive times, take the limit along <i>t</i><sub>n</sub> − <i>s</i> for any fixed positive <i>s</i>. Bounded square-norm convergence implies weak operator convergence in the trace representation. The negative motion also preserves the subalgebra.')
heading('Analyticity survives any bounded log-density perturbation')
p('Every exponential moment of <i>K</i><sub>0</sub> is trace finite. On shell <i>m</i>, positive powers of 1/<i>x</i> grow only polynomially in <i>m</i> and the finite measure has factor 1/<i>L</i><sub>m</sub>, with <i>L</i><sub>m</sub> ≥ 2<super><i>m</i></super>/(<i>m</i> + 1). For any bounded self-adjoint <i>B</i>, the upper tail of <i>K</i> = <i>K</i><sub>0</sub> + <i>B</i> is bounded by that of <i>K</i><sub>0</sub> shifted by the norm of <i>B</i>. Otherwise the higher spectral projection would intersect the complementary lower projection nontrivially by the finite trace dimension inequality. For the lower tail, <i>K</i> is bounded below by minus the norm of <i>B</i>.')
equation(r'z\longmapsto\mathrm{Tr}(D\,e^{izK}A e^{-izK})'
         r'\quad\mathrm{is\ entire}\qquad (D\in L^p,\ p>1,\quad A\ \mathrm{bounded}).',16)
p('Indeed the exponentials are entire in each finite trace power norm by spectral truncation, uniformly on compact sets. Use Hölder with exponents <i>p</i>, 2<i>p</i>/(<i>p</i> − 1) twice and infinity. The states from finite lists of bounded Kraus operators on the original input qualify.')
note('Limit of the conclusion',
     'Any nonzero probability difference in this class has only isolated zeros. Almost periodicity alone would not imply this. A continuous profile limit can lose both properties. A locally bounded family of analytic responses on a common complex strip would retain analyticity in a pointwise real limit by normal families.',True)
end([('Finite corner',em(2)),('Window bound',mark(11)),('Continuous limit',em(5)),('Prior obstruction',front(3))])


begin(8,'Return experiment    /    Keep only the middle record','Can the sender receive a reply?',
      'Use the same three interacting factors for both legs. Remove every route by which the sender could read its own unchanged input. A phase survives on arm two and produces a reply.')
# Each column shows the state on an arm at one stage.
table([('Arm','Start','After first duration t','Read after another t'),
       ('1','Encode sign ±','Reset to ψ','Measure real quadrature'),
       ('2','Biased trace','Keep its full marginal','Discard'),
       ('3','Encode +','Reset to the same + state','Discard')],
      [49,112,168,U-329],right=[],row=23)
p('Use the channels of page 3, including the shifted trace ν<sub>2</sub> on arm two. At the midpoint replace arms one and three by independent states as shown, discarding their previous contents and all correlations. Keep arm two untouched. The total channel is a tensor product of two replacements and an identity. Its timing and the fresh supplies are experimental choices.')
p('Call the difference of the two arm-two marginals δ<sub>t</sub> and the second leg effect on arm two <i>Y</i><sub>t</sub>, obtained by averaging over the reset inputs. Read (1 + Re <i>w</i><sub>b</sub>)/2 on arm one. The final difference is δ<sub>t</sub>(<i>Y</i><sub>t</sub>). At zero interaction the first difference vanishes and the second effect is a scalar.')
heading('One exchange on each leg')
p('Put <i>a</i><sub>j</sub> = <i>cd e</i><sub>j</sub>, λ = λ<sub>b</sub>, ω = log <i>b</i>, and <i>D</i><sub>j</sub> = ν<sub>j</sub>(<i>P</i><sub>r</sub> − <i>P</i><sub>1/r</sub>) with the corresponding arm label. For the middle arrow <i>w</i> = <i>w</i><sub>b</sub>, the first-order terms in the interaction picture are')
equation(r'\delta_t^{(1)}(w)=2i\lambda a_1 a_3 D_2\int_0^t e^{-i\omega u}\,du,',16)
equation(r'Y_t^{(1)}=-\frac{i\lambda a_3 D_1}{4}\int_0^t'
         r'\left(e^{i\omega(v+t)}w-e^{-i\omega(v+t)}w^*\right)\,dv.',15.7)
p('The sign difference contributes 2<i>a</i><sub>1</sub>. The third arm contributes <i>a</i><sub>3</sub> and selects the <i>b</i> term on each leg. The commutator with the real quadrature has opposite coefficients on the two orientations. Combining the two formulas gives')
equation(r'\delta_t(Y_t)=\lambda^2 a_1 a_3^2 D_1D_2\,t^2+O(t^3),\qquad'
         r'\lambda^2 a_1 a_3^2 D_1D_2\simeq-9.753\,10^{-10}.',16.1)
note('Why this is a test of the route',
     'This experiment leaves arm two unmeasured between legs. Its state is the only dependence on the sign after the replacements. In particular the second readout cannot be explained by a stored sign in the sender or by correlations left between the arms.')
end([('Original channels',front(5)),('Ordered probabilities',em(4)),('Two-body contrast',mutual(3))])


begin(9,'Return experiment    /    Certify which path carried the bit','One phase bit can block the reply',
      'The return signal has a definite sign at a finite duration. Randomizing just one phase on the retained arm destroys the signal at every duration without changing any of its position probabilities.')
heading('A lower bound for the full exchange')
p('On the square 0 ≤ <i>u</i>, <i>v</i> ≤ <i>t</i> the product of the terms on page 8 integrates cos(ω(<i>v</i> + <i>t</i> − <i>u</i>)). Its average is at least 1 − 2ω²<i>t</i>². Write <i>B</i> = (2<i>Mt</i>)²/[2(1 − 2<i>Mt</i>/3)]. The norms of the two first terms and their respective remainders satisfy')
equation(r'\|\delta_t^{(1)}\|\leq 8\lambda a_1 a_3 t,\quad'
         r'\|Y_t^{(1)}\|\leq\lambda a_3 |D_1|t/2,\qquad'
         r'\|R_\delta\|\leq4 a_1 B,\quad \|R_Y\|\leq B/2.',15.2)
p('The first bound uses the two commutators of the middle arrows against an arbitrary unit test. The remainders use the same expansion as page 4. The scalar part cancels against the state difference. Bound the three products containing a remainder by the products of these norm bounds.')
table([('Each leg','Leading magnitude ≥','Remainder ≤','Return magnitude ≥')]+
      [(a['duration'],)+tuple(f"{float(a[k]):.5g}" for k in ['first_lower','remainder','lower']) for a in read_table('return') if a['duration'] in ('0.0005','0.001','0.002','0.003')],
      [84,146,120,U-350],row=20)
p('Entries are rounded. At <i>t</i> = 0.002 on each leg, the signed probability difference is below −1.3 × 10<super>−15</super>. This rigorously certifies transmission. No practical statistical sensitivity is claimed.')
heading('An exact control at the midpoint')
p('The conserved depth difference gives a product unitary commuting with the clock. Choose θ = π/log <i>b</i>. The first factor interchanges the two sign preparations. The second leaves its initial diagonal state fixed.')
equation(r'e^{i\theta(R_1-R_2)}=e^{i\theta R_1}\otimes e^{-i\theta R_2}\otimes I.',16)
p('Consequently the second factor interchanges the two surviving marginals, in both directions. At the midpoint either apply that factor or leave arm two untouched with equal probability. The averaged states now agree exactly. This leaves every diagonal measurement unchanged and blocks all subsequent recovery from that record. No sign information can bypass it after the resets.')
end([('Conserved depths',front(3)),('Real coordinates',detect(13)),('Earlier finite probe',front(9))])


begin(10,'Event identity    /    When a return test would work','What mutual prompt influence implies',
      'There is a short argument for identifying events that uses causal order without a distance formula. Its hypotheses explain why it does not follow from the three-arm calculation alone.')
heading('Record what a positive response certifies')
p('Say A can influence B promptly at clock reading <i>s</i> if there are interventions at A at <i>s</i> that change an outcome at B at <i>s</i> + ε for arbitrarily small positive ε. Different trials may use different interventions, with all other inputs held fixed within each comparison. This definition requires only a family of probabilities and persistent record labels.')
p('A prompt influence in both directions is a measurable relation on those labels in the ideal limit. No finite threshold replaces the quantifier over arbitrarily short delays. The witnesses on pages 3-4 have contrasts tending to zero even where the derivatives stay nonzero.')
heading('A conditional identification theorem')
p('Assume that each persistent record <i>i</i> at <i>s</i> has a point event <i>X</i><sub>i</sub>(<i>s</i>) independent of the choice of writing or reading. Assume right continuity, a closed antisymmetric causal order and that an intervention can affect a readout only in its causal future. Then')
equation(r'A\ \mathrm{and}\ B\ \mathrm{promptly\ influence\ each\ other\ at}\ s'
         r'\quad\Longrightarrow\quad X_A(s)=X_B(s).',15.7)
p('For a sequence ε decreasing to zero we have <i>X</i><sub>A</sub>(<i>s</i>) preceding or equal to <i>X</i><sub>B</sub>(<i>s</i> + ε). Closedness and continuity give the same relation at <i>s</i>. Reverse the trial, possibly along another sequence. Antisymmetry of the two limiting relations proves equality. The converse would require available interactions and working detectors even at a common point.')
heading('Apply the theorem carefully')
p('In the interacting model, if the point assumptions hold for all the preparations on page 3, all three arms meet at time zero. The return on pages 8-9 gives another route for arms 1 and 2 if the retained state and its causal use both belong to arm 2 at the middle time. Take the limit of the two successive causal relations as both durations shrink. Again these arms leave no separation scale.')
note('The missing inference',
     'An arm is an algebra of operations, possibly spread over a region. The arithmetic data have not identified a persistent point shared by its incoming and outgoing probes. A locally registered event, a store of records and a port with an internal delay have different meanings for the return test.',True)
end([('Placed apparatus',front(10)),('Detector construction',detect(20)),('Unknown placement',second(14))])


begin(11,'Counterexample    /    Hold the measured clock fixed','A light ray with zero modular delay',
      'Give the experiment a conventional physical spacetime solely to check identifiability. Even the full boost law on one null coordinate permits a signal to travel without changing its clock reading.')
p('Use light speed one, <i>u</i> = <i>T</i> − <i>X</i> and <i>v</i> = <i>T</i> + <i>X</i>. Consider the family of timelike trajectories below in the left wedge. The same boost increases the reading <i>s</i> by the same amount on every trajectory.')
equation(r'u=e^s,\qquad v=-b e^{-s},\qquad b>0,\qquad'
         r'(u,v)\longmapsto(e^t u,e^{-t}v).',16.8)
p('Causality means that neither null coordinate decreases. Sending from trajectory <i>i</i> to trajectory <i>j</i> therefore requires')
equation(r's_{\mathrm{out}}-s_{\mathrm{in}}\ \geq\ \max\{0,\log(b_j/b_i)\}.',17.5)
# A null-coordinate diagram with the future cone in the upper right.
top=y
bar(M,top,U,187,faint)
def xy(u,v):
    return M+18+77*u,top+29-25*v
def link(a,b,color,lw=1):
    segment(*a,*b,color,lw)
for b,col in [(4,ink),(1,teal)]:
    z0=b/5.25
    for j in range(120):
        u=z0+(4.22-z0)*j/120
        v=z0+(4.22-z0)*(j+1)/120
        link(xy(u,-b/u),xy(v,-b/v),col,1.25)
a=xy(1,-4); b=xy(1,-1); d=xy(4,-1)
for x0,x1 in [(a,b),(b,d)]:
    link(x0,x1,orange,1.8)
for xpos,ypos in [a,b,d]:
    c.setFillColor(HexColor(orange));c.circle(xpos,H-ypos,3.5,fill=1,stroke=0)
for dx in [-4,4]:
    link((b[0]+dx,b[1]+12),b,orange,1.2)
    link((d[0]-12,d[1]+dx),d,orange,1.2)
text(a[0]+10,a[1]+12,'Send at s = 0','SB',8.6,ink)
text(b[0]-29,top+17,'Receive at s = 0','SB',8.6,teal)
text(d[0]+10,d[1]+59,'Earliest return at log 4','SB',8.6,ink,'right')
text(M+356,top+26,'NULL COORDINATES','SB',8,grey)
text(M+356,top+49,'u increases right','Sans',9,grey)
text(M+356,top+65,'v increases up','Sans',9,grey)
text(M+356,top+99,'Source   b = 4','SB',9.3,ink)
text(M+356,top+117,'Target    b = 1','SB',9.3,teal)
text(M+356,top+135,'Light paths','SB',9.3,orange)
y+=201
p('With <i>b</i><sub>i</sub> = 4 and <i>b</i><sub>j</sub> = 1, a right-moving null signal has the same <i>u</i> at both ends. At <i>s</i> = 0 the elapsed inertial time and distance are both 3/2. With both parameters equal to 4 the same reading describes one event. A real return to the source distinguishes them in the ideal light-speed experiment.')
equation(r'\Delta s_{\mathrm{out}}+\Delta s_{\mathrm{return}}\ \geq\ |\log(b_j/b_i)|.',16.2)
note('Which delay is being compared?',
     'The lags are increments of log u, the boost parameter. Proper time on one trajectory is √b times that increment. The parameter b here labels a possible placement. It has no relation to the rational mark 3/2 or to the coupling on page 2.')
end([('Complementary clocks',origin(10)),('Dilation comparison',second(4)),('Null-line realization',em(12))])


begin(12,'Operational ambiguity    /    Compare all accessible outputs','What the two arrangements can share',
      'The two placements can agree on more than a first arrival time. To say exactly what is indistinguishable we must specify which interventions can be made.')
heading('One null channel with all its input and output settings')
p('At each label <i>u</i>, let an incoming bundle of records undergo a specified comparison or scattering operation <i>S</i>(<i>u</i>) with outgoing records at that label. It could be a fixed arithmetic pulse on internal factors, or a pointwise two-port rotation. A contact realization places all ports on the same trajectory. A second realization puts the incoming bundle on the outer trajectory and transmits along constant <i>u</i> to the inner one.')
p('Along the ray the operation can act in the travelling records. Splitting any pointwise unitary into two factors with one applied at each end gives the very same transfer. The second realization has strictly positive inertial duration. The maps on labelled inputs are identical even on inputs entangled with a reference. For any sequence of available inputs and output tests the joint law agrees by composition, including feedback when the same feedback routes are available.')
table([('Input b','Output b','Minimum lag','Return lag','Elapsed T at s = 0')]+
      [(a['incoming'],a['outgoing'],f"{float(a['lag']):.5f}",f"{float(a['reverse_lag']):.5f}",f"{float(a['physical_duration']):.2f}") for a in read_table('null') if float(a['log_u'])==0],
      [78,84,103,92,U-357],row=20)

heading('A reply to a register can travel forward in space')
p('Exchanging the incoming labels can test both blocks of a scattering matrix while all outputs travel along the same null direction. The reset experiment makes the distinction sharper.')
p('Run the first leg on trajectory 4. At its end carry the retained arm along constant <i>u</i> to trajectory 2, reset the other arms there and run the second leg. Carry the result along constant <i>u</i> to trajectory 1. Taking the boost reading as the clock setting gives exactly the same channels and phase control as running every stage on trajectory 4. This realizes the recorded circuit causally, even as the two durations shrink.')
note('Scope of the ambiguity',
     'The abstract sender factor receives the reply in both circuits. Its readout returns to the original physical site in only one. Demanding persistent point locations excludes the second circuit. Neither placement is derived from ATG.',True)
end([('One coordinate',front(10)),('A second cut',second(5)),('Common placement issue',origin(13))])


begin(13,'Continuous scalar experiment    /    A different representation','Can the responses define an order?',
      'We now seek divisions of the record space for which later inputs cannot affect earlier outputs. The search starts with no coordinate on that space. Only the two modular frequencies are specified.')
p('Use the continuous scalar profiles from the earlier height or heat construction. This is a limit of packet matrix elements, distinct from a subspace of the recurrent finite corner. Use one copy of the following space on each of two ports, A and B. Reality refers to the original real smears.')
equation(r'\mathcal{H}=L^2(\mathbb{R},dk),\quad D_s f(k)=e^{isk}f(k),\qquad'
         r' J f(k)=\overline{f(-k)},\qquad V_a f(k)=f(k-a).',15.5)
p('Here <i>s</i> parametrizes the common rescaled modular action. The labels 3/2 and 4/3 have frequencies α = log(3/2)/(2π) and β = log(4/3)/(2π). Take a coherent sum of two transfer blocks')
equation(r'C=c_1 C_1+c_2 C_2,\qquad C_i=V_{a_i}M_{d_i},\quad'
         r'(a_1,a_2)=(\alpha,\beta),\quad c_1 c_2\ne0.',16.5)
p('The coefficients are fixed, and <i>M</i> denotes multiplication by a bounded positive gain <i>d</i><sub>i</sub>, nonzero almost everywhere. For the original tagged matrix element it is the rate times a source overlap. The spectral sign gives unit gain. More generally take the odd part of a bounded monotone spectral reading, positive on the sampled strengths, as on page 7 of the previous study.')
heading('Use probabilities to test for a forbidden transfer')
p('Assume access to the two directions of the leading response. In a two-port realization with self-adjoint generator acting by (<i>f</i>,<i>l</i>) mapping to (<i>C</i>*<i>l</i>,<i>Cf</i>), prepare a unit input <i>f</i> and measure the output along a unit test <i>l</i>. The short-duration coefficient is')
equation(r'\lim_{\epsilon\downarrow0}\epsilon^{-2}\Pr(f\longrightarrow l)'
         r'=|\langle l,C f\rangle|^2.',16.7)
p('The other direction at positive duration gives the same expression with the adjoint. This follows by differentiating the unitary at zero. Only forbidden probabilities are needed for the exact test.')
note('Access assumptions',
     'The scalar preparations, phase-coherent combination and output projections are experimental resources. Obtaining the leading block from a compression does not establish autonomous evolution by that block. The duration ε is independent of the common modular setting s.',True)
end([('Height and heat packets',coin(3)),('Tagged transfer',coin(2)),('Readings',coin(7)),('Polar limit',mark(21))])


begin(14,'Response test    /    No initial position operator','Search for a division of the records',
      'An orthogonal projection on each port specifies a candidate set of later inputs. We can test a proposed division entirely by zeros in the two directions of response.')
p('Let <i>P</i> and <i>Q</i> be nonzero proper projections on A and B that commute with the real structure <i>J</i>. This makes them the complexifications of subspaces of real smears. No support assumption is imposed. Use two common clock settings, moving both preparation and measurement by <i>D</i><sub>s</sub>.')
equation(r'C(s)=D_s^* C D_s=\sum_{i=1}^2 c_i e^{-isa_i} C_i,\qquad'
         r's=0,\quad s_*=\frac{\pi}{\alpha-\beta}.',16)
p('Require no influence from later inputs to earlier outputs, in either direction at these settings. Each equality tests every input and output in the indicated subspaces. For real inputs and tests the same conclusion extends by complex linearity.')
equation(r'(I-Q)C(s)P=0,\qquad (I-P)C(s)^*Q=0.',18)
heading('What is learned from just those zeros?')
p('Taking the adjoint of the second condition shows that the two missing blocks are exactly the off-diagonal parts of the comparison relative to the division. Both conditions together are equivalent to')
equation(r'Q C(s)=C(s)P.',17.5)
p('The two phases change relative sign between the settings. Sum and difference after removing the common phase yield both intertwining equations separately. In particular one need not assume that each comparison already respects the division.')
equation(r'Q C_i=C_i P,\qquad [P,C_i^* C_i]=0,\qquad'
         r'Q V_{a_i}=V_{a_i} P.',16.6)
p('For the last equality take the positive square root of the middle operator to get commutation with the gain. Cancel it on its dense range. This uses positivity almost everywhere and requires no bounded inverse.')
note('What is being quantified',
     'The common setting difference is 2π²/log(9/8), about 167.59. Each setting labels a family of response tests. Two measured numbers on one pair of records would not establish the operator identities.')
end([('Two-frequency isolation',coin(17)),('Positive gains',mark(21)),('Scalar phases',mutual(6))])


begin(15,'Reconstruction    /    The surviving projections','A common measurable coordinate',
      'The splitting test is rigid. Whenever a nontrivial solution exists, both ports use exactly the same division, and both gains must be constant for the arithmetic readings under study.')
heading('The two port projections coincide')
p('The real structure reverses the sign of each frequency shift. Conjugate the last identity on page 14 by <i>J</i>. It gives the same relation for the negative shift. Hence')
equation(r'Q=V_{a_i}P V_{-a_i}=V_{-a_i}P V_{a_i},\qquad'
         r'[P,V_{2a_i}]=0\qquad(i=1,2).',16.5)
p('The ratio α/β is irrational by unique factorization. The two doubled frequencies generate a dense additive subgroup. Strong continuity gives every real frequency shift. Consequently <i>P</i> commutes with every shift and <i>Q</i> equals <i>P</i>.')
p('Only now introduce the Fourier dual coordinate <i>z</i>. Use the positive sign for the transform from <i>z</i> to <i>k</i>. All shifts act by multiplication by exp(−<i>iaz</i>). Their commutant is the multiplication algebra, so <i>P</i> is restriction to a measurable set <i>E</i> in this representation.')
heading('Why any residual arithmetic attenuation forbids a split')
p('The earlier tail estimate proves that each raw positive gain has finite exponential moments of every order in <i>k</i>. For a bounded reading with a right limit at zero, the resulting gain tends to that limit in measure on unit intervals escaping to infinity. Subtract the limit, obtaining a bounded function <i>v</i> with vanishing absolute integral on those intervals.')
p('By page 14, <i>P</i> commutes with the multiplier by <i>v</i> and with all its translates. If <i>v</i> is nonzero, Gaussian averaging gives a nonzero continuous function tending to zero at both ends. The average is nonzero by injectivity of Gaussian convolution on bounded functions, using the nowhere vanishing Fourier transform on compact test sets.')
p('Rational translates of this continuous function separate points. Otherwise it would have a nonzero period. Their countable joint map is a Borel injection and generates the Borel sets. Thus <i>P</i> commutes with all frequency multipliers as well as shifts. It is scalar, contrary to the proposed division.')
note('Converse',
     'For constant positive gains any common restriction in z passes the two-direction test. Thus for this class of readings existence of just one nontrivial division forces the reversible comparison up to scale.')
end([('Arithmetic decay',coin(4)),('Two packet estimates',coin(5)),('Generated algebra',coin(8))])


begin(16,'Order    /    Select nested divisions','The clock orders the surviving cuts',
      'The projections of page 15 give measurable subsets. One additional test on these same projections singles out all the half-lines in the reconstructed coordinate.')
p('Retain those solutions whose later space shrinks when both records are advanced. The test is expressed using only the common modular representation. Subspace containment can equivalently be checked by zero transition probabilities to every vector in the complementary space.')
equation(r'P_s=D_s P D_s^*\leq P\qquad(s\geq 0).',18)
p('In the coordinate obtained on page 15, <i>D</i><sub>s</sub> translates a profile to the right. Thus <i>E</i> + <i>s</i> lies in <i>E</i> up to null sets. To avoid choosing exceptional sets for uncountably many shifts, convolve the indicator with a positive smooth approximate identity. Each smoothed function is nondecreasing and the functions converge at all Lebesgue points. The indicator therefore agrees almost everywhere with a nondecreasing function. A proper nonzero solution has the form')
equation(r'P=Q=M_{\mathbf{1}_{[z_0,\infty)}}\qquad(z_0\in\mathbb{R}).',18)
p('Every such cut works, and the clock takes any one to any other. Reversing the chosen direction of clock advance selects the opposite family. The two-port response has determined an ordered line up to its origin with the given time convention.')
heading('The link to rational overlap')
p('For a pair of profiles <i>f</i>, <i>l</i> in opposite halves, all rational overlaps vanish. More generally the full set of common projections of page 15 separates two vectors exactly when their supports in the recovered coordinate are disjoint up to null sets. If <i>g</i>, <i>h</i> are their inverse transforms,')
equation(r'\langle l,V_{\kappa_r} f\rangle=\int e^{-i\kappa_r z}\overline{h(z)}g(z)\,dz,\qquad'
         r'\kappa_r=\log(r)/(2\pi).',16)
p('Vanishing for all positive rational labels is equivalent to a zero product by continuity and Fourier uniqueness. This recovers the desired arithmetic disjointness for the cuts defined by the test.')
note('What order supplies',
     'Nesting is a criterion on candidate solutions. It can be checked without presupposing a spatial chart. Interpreting these subspaces as the physical past and future, or as local von Neumann algebras, is a further step. The projection order alone supplies neither interpretation.',True)
end([('Overlap test',mutual(7)),('Physical disjointness',coin(16)),('Local net from additional data',em(12))])


begin(17,'Applying the criterion    /    The two actual readings','What the original transfer would reveal',
      'For the raw arithmetic transfer even a directed silence test is too strong in the scalar log charts. The absence of an exact first arrival has a different proof here from that on the finite corner.')
heading('No interval of zero output in any allowed scalar chart')
p('Take a single forward label with its original gain <i>d</i>. Grant arbitrary unitary scalar identifications of the two ports that commute with the modular clock. Their multipliers <i>m</i><sub>A</sub>, <i>m</i><sub>B</sub> have modulus one. On any input <i>f</i> in the frequency space the outgoing transform has the form')
equation(r'y(k+a)=\overline{m_B(k+a)}\,d(k)\,m_A(k)\,f(k).',17.6)
p('Boundedness and the exponential moment estimate on the raw gain give, for every positive <i>t</i>,')
equation(r'\int e^{t|k|}|y(k+a)|\,dk\leq \|f\|_2'
         r'\left(\|d\|_\infty \int e^{2t|k|}d(k)\,dk\right)^{1/2}<\infty.',16.6)
p('The inverse Fourier transform is therefore entire in the dual variable. It is nonzero for every nonzero input as a function, since the gain is positive almost everywhere. It cannot vanish on any open interval. In particular, every earlier interval has some detecting test. A special detector can still miss the signal. For a sum of two labels, cancellation at both settings on a given interval would force each term to vanish there.')
heading('What changes when we take the reversible part?')
p('The sign of the compressed two-port generator removes the gain. Its transfer acts pointwise in the recovered coordinate. The previous signed integral reconstructs this sign strongly, with a finite-time bound on compact frequency bands. Its physical implementation by an autonomous arithmetic interaction remains open.')
p('A single direction alone can still mislead. Place the output a positive log shift <i>L</i> later so the map becomes <i>D</i><sub>L</sub><i>C</i> with constant gains. It takes every later subspace into itself. The adjoint shifts earlier and fails that test. A genuine return with its own positive travel delay would have a different operator.')
note('Physical scope',
     'These are transfers on the scalar packet space. A selected port amplitude with analytic tails is not evidence for faster than light signalling. The binary intervention probabilities on pages 3-5 belong to the original arithmetic arms.',True)
end([('Source decay',coin(5)),('Delay comparison',coin(6)),('Spectral sign',coin(11)),('Physical phases',second(14))])


begin(18,'Stability    /    A counterexample even with exact nesting','One missed mode changes the cut',
      'A uniform error in response need not bound the operator norm error in the recovered projections. This remains true with the real structure and a perfectly nested family of proposed cuts.')
p('In the recovered log coordinate take the positive half-line projection <i>P</i><sub>0</sub>. Inside it remove the single unit vector below, with λ &gt; 0. Use the same projection on both ports.')
equation(r'v_\lambda(z)=\sqrt{2\lambda}\,e^{-\lambda z}\mathbf{1}_{z\geq0},\qquad'
         r'P^\lambda=P_0-|v_\lambda\rangle\langle v_\lambda|.',17)
p('This real projection is nested under the clock. Translating a function from its range by <i>s</i> ≥ 0 keeps positive support and multiplies its zero inner product against the exponential by exp(−λ<i>s</i>). The translated spaces exhaust the line toward the past. Indeed, for each compact test, the removed translate has inner product tending to zero as it recedes.')
p('Its distance in operator norm to every true cut is one. For a true endpoint at or below zero, test the missing vector. For an endpoint above zero take a unit function before that endpoint, supported in the positive interval and orthogonal to the exponential.')
heading('What the response detects')
p('For a unit polar shift the defect is the norm of the commutator with the removed rank-one projection. Multiplication by exp(−<i>iaz</i>) has expectation 2λ/(2λ + <i>ia</i>) on the missing mode. The distance between the two corresponding rank-one projections gives')
equation(r'\|[P^\lambda,V_a]\|=\sqrt{1-|\langle v_\lambda,V_a v_\lambda\rangle|^2}'
         r'=\frac{|a|}{\sqrt{4\lambda^2+a^2}}.',16.7)
table([('λ','First label','Second label','Average bound','Cut distance')]+
      [(a['lambda'],)+tuple(f'{float(a[k]):.6g}' for k in ['first','second','combined_upper','projection_distance']) for a in read_table('leakage') if a['lambda'] in ('1.0','16.0','256.0','1024.0')],
      [63,102,112,121,U-398],row=20)
p('For the equal average of the two steps the fourth column bounds both forbidden amplitudes at every common clock setting by the triangle inequality. Their leading probabilities are bounded by its square. The last column remains exactly one.')
end([('Earlier common phase',second(14)),('Gain sensitivity',coin(15)),('Finite measurements',mutual(17))])


begin(19,'Stability    /    A positive bound for specified probes','Which overlaps remain trustworthy?',
      'A cut can be badly determined in operator norm while its overlaps on well controlled probes stay small. The next estimate uses unit polar steps and errors in measured amplitudes.')
p('Suppose each forbidden block on page 14 has norm at most ε at both settings, on complexified input spaces. The two blocks have orthogonal sources and ranges. Thus the norm of the entire intertwining error is at most ε. Separating the two settings by a half sum and difference gives')
equation(r'\|Q V_{\pm a_i}-V_{\pm a_i}P\|\leq\delta,\qquad'
         r'\delta=\epsilon/\min_i |c_i|.',16.7)
p('Reality gives the negative shifts. Taking adjoints gives the same bounds with <i>P</i> and <i>Q</i> interchanged. To go from A to B, choose <i>m</i> and <i>n</i> signed steps of the two types with odd total length <i>N</i> = |<i>m</i>| + |<i>n</i>|. Alternate ports and telescope the intertwining errors. For unit <i>f</i> in the range of <i>P</i> with square-integrable weak derivative and unit <i>l</i> in the kernel of <i>Q</i>,')
equation(r'|\langle l,V_{\kappa_r}f\rangle|\leq N\delta+'
         r'|\kappa_r-m\alpha-n\beta|\,\|f^\prime\|_2.',17)
p('The second term follows by integrating the translation derivative. Odd combinations remain dense because they contain α plus the subgroup of doubled steps. The estimate uses algebraic consequences of the two response tests. It does not require execution of all the steps.')
heading('Example for label 257/256')
table([('m','n','Length','Frequency error','Overlap bound')]+
      [(a['m'],a['n'],a['length'],f"{float(a['frequency_error']):.6g}",f"{float(a['bound']):.6g}") for a in read_table('odd') if a['label']=='257/256' and int(a['budget']) in (101,301,1001,3001,10001,30001)],
      [71,69,84,133,U-357],right=[0,1,2,3,4],row=19.5)
p('Here δ = 10<super>−7</super> and the derivative norm is at most one. The search minimizes frequency error within each odd length budget. Among these rows the 559-step bound is best. Greater frequency precision eventually loses to accumulated response error. The estimate is conditional on uniform block tests, stronger than a few observed zeros.')
end([('Earlier shift approximations',coin(14)),('Meaning of the overlap',mutual(7)),('Precision limits',coin(15))])


begin(20,'Conclusion    /    What the response identifies','Three meanings of a direct signal',
      'The arithmetic model lets us distinguish an interaction term, recover a candidate order and test a possible return. The physical meaning of each inference depends on what the ports represent.')
table([('Observation','Inference','Pages'),
       ('Mixed sign contrast at first order','All three arms enter the generator directly','3-4'),
       ('Position response at second order','A detector can miss that linear term','5'),
       ('No strict waiting interval','The internal clock gives no travel front','6-7'),
       ('Reset and return','One phase bit can block the reply','8-9'),
       ('Mutual prompt influence at points','Coincidence if the causal order is closed¹','10'),
       ('One unchanged null time','A positive flight time is still possible','11-12'),
       ('Two-way zeros and nesting','Common cuts for the reversible steps','13-16'),
       ('A residual raw gain','No such cut in the scalar model','17'),
       ('Small leakage','Probe bounds without norm stability','18-19')],
      [193,251,U-444],right=[2],row=21)
p('¹ This inference also uses antisymmetry, continuous point assignments and causal validity of the recorded signals. In particular both directions must use the same physical records.',size=11.5,lead=14.4)
heading('What the arithmetic data have fixed')
p('The direct term can be tested without a spatial metric, and without keeping an outcome from the two sending channels. For the specified continuous comparisons a nontrivial division with no transfer to the earlier side fixes the gains and the common support algebra. The modular motion orders its nested cuts.')
heading('What has yet to be derived')
p('The original linear transfer does not admit those divisions. Spectral sign is available mathematically. Its selection as a physical comparison, access to its full response and the identification of the same event on both sides of each port require independent justification. Even exact agreement on one null stream leaves room for propagation along it.')
note('Next test',
     'Can the modular inclusions of the actual writing and reading operations certify that both occupy the same shrinking regions throughout the return experiment? The algebraic reset controls where the bit survives. It does not identify a physical worldline.')
end([('Earlier question',coin(18)),('Two physical cuts',second(18)),('Common origin',origin(18)),('Local net',em(12))])

c.save()
with fitz.open(tmp/'body.pdf') as pdf:
    for pg,rect,data in formulas:
        with fitz.open(stream=data,filetype='pdf') as src:
            pdf[pg].show_pdf_page(rect,src,0)
    pdf.save('causal-contact.pdf',garbage=4,deflate=True,use_objstms=1)
with fitz.open('causal-contact.pdf') as pdf:
    for pg in pdf:
        assert len(pg.get_links())>=3 and '\ufffd' not in pg.get_text()
        assert all(ch[1] for span in pg.get_texttrace() for ch in span['chars']),pg.number+1
scratch.cleanup()
