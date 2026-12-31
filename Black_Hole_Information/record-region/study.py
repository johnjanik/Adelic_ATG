from pathlib import Path
import csv, tempfile
scratch=tempfile.TemporaryDirectory(prefix='atg-record-region-')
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
c.setTitle("Where is a persistent record?")
c.setAuthor("Adelic ATG · black hole information")
c.setSubject('Modular inclusions, arithmetic writing and reading, and the location of a return')
M=48; R=W-M; U=R-M
ink='#142D42'; teal='#096B63'; orange='#97411F'; grey='#435E70';line='#C9DAD9';pale='#EDF6F4';faint='#F5F7F9';light='#F9EFE8'
formulas=[]
revision='fd3c7582fa6d4fa662dc76b61d74e77e98c8c752'
url='https://github.com/johnjanik/Adelic_ATG/blob/'+revision+'/'
def note_link(name,page_num):
    if name in ('emergence','bekenstein','growth','modular','marking','inclusions'):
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
    text(R,36,'PERSISTENT RECORDS    /   %02d  OF  18'%i,'SB',8.1,grey,'right')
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
    if scale<.95:print('eqscale',page,round(scale,2))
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
            if w>widths[i]-14:print('Column warning',page,w,widths[i],a)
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
    text(M,807,'Adelic ATG   /   Where is a persistent record?','Sans',8.1,grey)
    text(R,807,'Baseline   '+revision[:7],'Mono',8.1,grey,'right')
    c.linkURL('https://github.com/johnjanik/Adelic_ATG/tree/'+revision,(R-104,H-812,R,H-797),relative=0)
    c.showPage()

em=lambda pg:note_link('emergence',pg)
window=lambda pg:note_link('modular',pg)
detect=lambda pg:note_link('detectors',pg)
front=lambda pg:note_link('fronts',pg)
prior=lambda pg:note_link('causal-contact',pg)
cut=lambda pg:note_link('second-cut',pg)
origin=lambda pg:note_link('common-origin',pg)
paired=lambda pg:note_link('paired-cuts',pg)
bound=lambda pg:note_link('null-bound',pg)
mark=lambda pg:note_link('marking',pg)
takesaki='https://doi.org/10.1016/0022-1236(72)90004-3'
az='https://arxiv.org/abs/math/0412061'
def data(filename):
    with open(filename+'.csv',encoding='utf8') as fd:
        return list(csv.DictReader(fd))

def arrow(x0,x1,t,col):
    segment(x0,t,x1,t,col,1.3)
    segment(x1-4,t+3,x1,t,col,1.3)
    segment(x1-4,t-3,x1,t,col,1.3)

begin(1,'Result    /    What the sign can establish','Where is a persistent record?',
      'Can modular inclusions force the writer and reader of one arithmetic record into the same shrinking physical regions during a return experiment? The present data leave that location open.')
note('A positive result inside the record',
     'The writer determines a canonical reduced reader. Together with its own modular rotations this reader generates exactly the writer algebra. It retains 80.83% of the leading reply. The full reader also tests transitions beyond the ones used in writing.')
p('Consider consecutive applications of the rational dilation 3/2 wherever both endpoints remain in the window. A sign is written on the first step of each chain. The original reader sums the steps. The figures below give contributions to the leading response after erasing the sender and keeping the middle record.')
top=y
bar(M,top,U,106,faint)
for j in range(5):
    x=M+35+108*j
    c.setFillColor(HexColor(ink))
    c.circle(x,H-top-43,4,stroke=0,fill=1)
    text(x,top+28,str(j),'SB',9.5,grey,'center')
    if j!=4:
        col=teal if j==0 else orange
        arrow(x+9,x+98,top+43,col)
text(M+89,top+70,'80.83%','SB',12,teal,'center')
text(M+197,top+70,'17.00%','SB',12,orange,'center')
text(M+359,top+70,'2.17% combined','SB',12,orange,'center')
for x,s in [(89,'Written step'),(197,'Second step'),(359,'All later steps')]:
    text(M+x,top+90,s,'Sans',9.5,grey,'center')
y+=118
heading('How far does the identification go?')
table([('Test','Result','Pages'),
       ('Same record','The full reading history contains the writer','2-6'),
       ('Same two probabilities','A calibrated local replacement suffices','7-8'),
       ('Same effect on all inputs','Every finite truncation misses norm 1/2','9-10'),
       ('Same modular histories','A distant part of the reader can be hidden','11-13'),
       ('Same shrinking interval','Fixed histories obstruct this at a positive point','14-15'),
       ('Same physical event','One null coordinate leaves a second free','16-18')],
      [148,296,U-444],right=[2],row=22)
p('The calculation uses the earlier interacting modular state and its independent sign preparations. The interval results use the selected continuous current representation. These are distinct clocks. Their identification as one physical evolution remains unproved.')
end([('Return experiment',prior(8)),('History inclusion',cut(3)),('Current net',em(12)),('Placed apparatus',detect(20))])


begin(2,'Setup    /    Which modular inclusions?','Keep three clocks separate',
      'The same word, time, has been used for an internal arithmetic phase, the duration of an interaction and the dilation of an ambient interval. Each has a different job here.')
p('Take the finite arithmetic factor with window and normalized reference laws below. The finite coordinate <i>y</i> has Haar measure. Both laws first take the identity coefficient. Write <i>L</i><sub>m</sub> for the least common multiple of 1 through <i>m</i>.')
equation(r'0<x\leq 1,\quad y\in L_{\lfloor 1/x\rfloor}\widehat{\mathbb{Z}},\qquad'
         r'd\tau=\frac{dx\,dy}{V},\quad d\psi=\frac{dx\,dy}{Z x}.',16.7)
p('The partial isometry <i>w</i><sub>q</sub> multiplies both coordinates by the positive rational <i>q</i>, with both ends in the window. Put <i>P</i><sub>q</sub> = <i>w</i><sub>q</sub>*<i>w</i><sub>q</sub>, <i>h</i><sub>q</sub> = τ(<i>P</i><sub>q</sub>) and <i>R</i> = −log <i>x</i>. A product of arrows has degree equal to the product of the labels. Its position restrictions are diagonal.')
heading('1. The record state')
equation(r'\sigma^\psi_u(w_q)=q^{-iu}w_q,\qquad'
         r'\psi(w_q D w_q^*)=q^{-1}\psi(D)\quad(0\leq D\leq P_q,\ D\ \mathrm{diagonal}).',15.3)
p('This follows from the ratio of the real densities and the product formula for Haar measure. The clock rotates the phase on each transition.')
heading('2. The two legs of the return')
equation(r'G=\sum_{q>1}\lambda_q(J_q+J_q^*),\qquad'
         r'J_q=w_q\otimes w_q\otimes w_{1/q^2},\qquad\lambda_q=h_q^2h_{q^2}.',16)
equation(r'K=R_1+R_3+G,\qquad \alpha_t=\mathrm{Ad}\, e^{itK},\qquad'
         r'2\sum_{q>1}\lambda_q<M=0.027.',16.1)
p('This is the modular flow for density proportional to exp(<i>K</i>) under the product trace. The coefficient of <i>G</i> is chosen to be one. Both the product flow and this interacting clock are recurrent on the original records. Neither gives a proper half-sided inclusion there.')
heading('3. The ambient vacuum')
p('In the selected fluctuation representation the vacuum modular group of the origin half-line gives the dilation <i>V</i><sub>s</sub> with length multiplier exp(<i>s</i>). It moves the placed apparatus. The parameter <i>s</i> is independent of <i>u</i> and <i>t</i>.')
end([('Window',window(6)),('Norm bound',front(9)),('Perturbed state',prior(2)),('Recurrence',prior(7)),('Vacuum flow',em(11))])


begin(3,'Protocol    /    The actual writer and reader','Keep only the middle record',
      'The writer acts on the first arm. The original reader tests that arm after it has been completely replaced. All sign dependence must pass through the second arm.')
p('Use <i>b</i> = 3/2 and <i>w</i> = <i>w</i><sub>b</sub>. The first eligible edge starts at a point with no incoming step. Define')
equation(r'P=w^*w,\quad Q=ww^*,\quad E=P(1-Q),\quad T=wE,\quad F=TT^*.',16.5)
p('The projections <i>E</i> and <i>F</i> are disjoint. The two writing channels have Kraus operators')
equation(r'L_\pm=c E\pm d T,\qquad 1-E,\qquad c=3/5,\quad d=4/5.',17)
p('Indeed <i>L</i><sub>±</sub>*<i>L</i><sub>±</sub> = <i>E</i>. Denote the outputs from ψ by ψ<sub>±</sub>, put <i>e</i> = ψ(<i>E</i>) and <i>a</i><sub>1</sub> = <i>cde</i>. The third input η is the same plus preparation at label <i>b</i>² with corresponding amplitude <i>a</i><sub>3</sub>. The second input ν is the trace shifted with Kraus operators <i>w</i> and 1 − <i>P</i>. Its trace density is 1 − <i>P</i> + <i>Q</i>.')
table([('Arm','Before the first leg','After the reset','At the end'),
       ('1','Write the sign','Replace by ψ','Read B'),
       ('2','Prepare ν','Keep its marginal','Discard'),
       ('3','Prepare η','Replace by η','Discard')],
      [56,154,169,U-379],right=[],row=22)
p('The original effect is <i>B</i> = 1/2 + <i>C</i> with <i>C</i> = (<i>w</i> + <i>w</i>*)/4. To test which transitions matter, also take a diagonal projection <i>D</i> ≤ <i>P</i> and set <i>C</i><sub>D</sub> = (<i>wD</i> + <i>Dw</i>*)/4. The original case has <i>D</i> = <i>P</i>.')
heading('Pull the measurement back to the input')
equation(r'Y_t(D)=(\psi\otimes\mathrm{id}\otimes\eta)\,\alpha_t(C_D\otimes 1\otimes 1),',16.2)
equation(r'\Phi_t(X)=(\mathrm{id}\otimes\nu\otimes\eta)\,\alpha_t(1\otimes X\otimes 1),\qquad'
         r'Z_t(D)=\Phi_t(Y_t(D)).',15.5)
p('These are centered operators. The actual two probabilities are 1/2 + ψ<sub>±</sub>(<i>Z</i><sub>t</sub>(<i>D</i>)). The reset is an externally specified operation. The internal evolution on both legs is the same.')
note('A control without either leg',
     'The expectations of w in the two sign states are opposite and have magnitude <i>a</i><sub>1</sub>. Reading B immediately distinguishes them by <i>a</i><sub>1</sub>, about 0.15777. This control identifies a common transition. It would give no such distinction after the reset with the interaction switched off.')
end([('Sign channels',prior(3)),('Midpoint reset',prior(8)),('Phase control',prior(9)),('Source mass',front(9))])


begin(4,'Theorem    /    The complete returned observable','Only two rational labels survive',
      'For every leg duration, the centered effect on the retained record and its pullback to the sender have only degrees 3/2 and 2/3. All the rational terms of the interaction are included.')
p('Write a degree <i>r</i> operator as <i>w</i><sub>r</sub> times a diagonal coefficient on its source. The sum of the two degree spaces is norm closed. The two coefficients are isolated by the corresponding Fourier projections of the crossed product. A diagonal input kills every nonidentity degree.')
heading('Follow the labels through both slices')
p('Use the interaction picture with free log density <i>R</i><sub>1</sub> + <i>R</i><sub>3</sub>. Each forward term <i>J</i><sub>q</sub> acquires the phase exp(<i>it</i> log <i>q</i>), with the opposite phase for the adjoint. In a nested commutator, let <i>r</i> be the product of the signed labels, using inverse labels for adjoints. Left and right placements of the insertions give the same degrees.')
table([('Observable at the start of a calculation','Arm 1','Arm 2','Arm 3'),
       ('Final step of degree l = b or 1/b','lr','r','1/r²'),
       ('Middle step of degree l = b or 1/b','r','lr','1/r²')],
      [270,73,79,U-422],row=23)
p('In the first row the reset law ψ forces <i>lr</i> = 1. This leaves degree <i>r</i> on arm two. In the second row the diagonal law ν imposes the same equality and leaves degree <i>r</i> on arm one. The bounded perturbation has an absolutely norm convergent interaction series at each finite time, so the conclusion passes through the sums. Both zero-insertion terms vanish.')
heading('A stronger error estimate from the third arm')
p('On either contributing third-arm degree only a single cross term of the plus preparation survives. For a contraction <i>X</i> its absolute expectation is at most <i>a</i><sub>3</sub>. Indeed apply Cauchy-Schwarz to the third-arm partial isometry and its initial projection in ψ. Both have squared vector norm equal to the source mass.')
p('Write superscript [1] for one insertion. For <i>z</i> = 2<i>M</i>|<i>t</i>| &lt; 3 let <i>H</i> = <i>z</i>²/[2(1 − <i>z</i>/3)]. On the two middle degrees we obtain')
equation(r'\|Y_t-Y_t^{[1]}\|\leq a_3 H/4,\qquad'
         r'\|(\Phi_t-\Phi_t^{[1]})(X)\|\leq a_3 H\|X\|.',16.3)
p('For each fixed signed word in the first row, at most one orientation of the final effect survives, with norm at most 1/4. In the second row bound the whole middle input by its norm. The sum at order <i>n</i> costs at most <i>z</i> to power <i>n</i> divided by <i>n</i> factorial before these improvements. Sum from order two.')
end([('Arithmetic coefficients',window(4)),('Interaction phase',prior(2)),('Original remainder estimate',prior(9))])


begin(5,'Theorem    /    A uniform estimate before choosing inputs','What returns to the sender?',
      'The reset returns the original quadrature to leading order, even when the final detector sees only a selected part of the transition. The estimate is in operator norm on the first arm.')
p('Let λ = λ<sub>b</sub>, ω = log <i>b</i> and set')
equation(r'D_1(D)=(1-b^{-1})\psi(D),\qquad D_2=\nu(P-Q)=-2\tau(E),\qquad'
         r'k_D=\lambda^2a_3^2 D_1(D)D_2.',15.8)
p('Here τ(<i>P</i>) = τ(<i>Q</i>). The trace density of ν on page 3 gives the second equality. For the first commutator with <i>C</i><sub>D</sub>, the difference of the two participating projections has ψ expectation <i>D</i><sub>1</sub>(<i>D</i>). Thus, with <i>w</i> now on the indicated output arm,')
equation(r'Y_t^{[1]}=-\frac{i\lambda a_3D_1(D)}{4}\int_0^t'
         r'(e^{i\omega(v+t)}w-e^{-i\omega(v+t)}w^*)\,dv,',16.3)
equation(r'\Phi_t^{[1]}(w)=i\lambda a_3D_2\int_0^t e^{-i\omega u}\,du\ w^* .',16.3)
p('The free motion of the final effect contributes the offset <i>t</i>. The adjoint gives the other input. The product of the two integrals divided by <i>t</i>² averages exp(<i>i</i>ω(<i>v</i> + <i>t</i> − <i>u</i>)) over a square. Define sinc(<i>x</i>) = sin(<i>x</i>)/<i>x</i> with value one at zero.')
equation(r'\zeta_t=e^{i\omega t}\,\mathrm{sinc}^2(\omega t/2),\qquad'
         r'Z_t(D)=k_D t^2\,\frac{\bar\zeta_t w+\zeta_t w^*}{4}+R_t(D).',16.9)
equation(r'\|R_t(D)\|\leq a_3^2 H\left[\lambda |t|(1+D_1(D)/2)+H/4\right]=:\mathcal{E}_D(t).',16.3)
p('Indeed the one-insertion map on the two middle degrees has norm at most 4λ<i>a</i><sub>3</sub>|<i>t</i>|. Only two signed labels can occur, each with two commutator terms. The corresponding effect has norm at most λ<i>a</i><sub>3</sub><i>D</i><sub>1</sub>(<i>D</i>)|<i>t</i>|/2. Multiply the three terms with at least one remainder from page 4.')
note('A direction independent of the final selection',
     'For every nonempty selection of positive mass, dividing by k<sub>D</sub>t² recovers C in norm as t tends to zero. For the full effect at t = 0.002 the normalized remainder is below 0.0088. The division is mathematical. It does not amplify a physical detection probability.')
end([('Earlier two-leg signal',prior(8)),('Arm signs',prior(3)),('Arithmetic weights',front(9))])


begin(6,'Modular comparison    /    Two operations on one record','The writer is inside the reader history',
      'One can identify a precise common algebra before asking where it is placed. The relevant clock at this step is the modular action of the original state on arm one.')
p('Generate the writer algebra from the specified Kraus operators for both signs. Their sum and difference give <i>E</i> and <i>T</i>. These generate matrix units on <i>S</i> = <i>E</i> + <i>F</i>, with only scalars on the complement. The reader algebra includes the internal modular history of the real effect.')
equation(r'\mathcal{W}=\mathrm{vN}(1,T)\simeq M_2(\mathbb{C})\oplus\mathbb{C},\qquad'
         r'\mathcal{R}=\mathrm{vN}\{\sigma_u^\psi(B):u\in\mathbb{R}\}=\mathrm{vN}(1,w).',15.3)
p('The settings zero and π/(2 log <i>b</i>) isolate the two quadratures. Forming the source and range projections of <i>w</i> recovers <i>E</i>, hence <i>T</i>. Every element of the writer algebra commutes with <i>S</i>. But <i>wF</i> leads outside <i>S</i> and has positive source mass by page 7. The containment is strict.')
heading('What can we recover from the return history?')
p('A diagonal coefficient of a general returned arrow can encode more than <i>w</i> alone. Let the return history contain the centered effects at durations tending to zero and their internal modular rotations.')
equation(r'\mathcal{W}\ \subset\ \mathcal{R}\ \subseteq\ \mathrm{vN}\{\sigma_u^\psi(Z_{t_n}(P)):u\in\mathbb{R},\ t_n\downarrow0\}.',16.2)
p('Page 5 gives the second inclusion by norm closure. Equality there is not assumed. Even a single duration 0.002 recovers <i>E</i> and <i>F</i> as support data. Extract the forward component by two phase settings. Its diagonal multiplier on <i>P</i> differs from a constant of modulus at least 0.2499 by less than 0.0088 after normalization. The multiplier is invertible there, so the initial and final supports and the image of <i>E</i> agree with those of <i>w</i>. This support argument alone leaves a diagonal phase.')
note('Immediate overlap',
     'Even without rotating the reading, [E,B] = (T* − T)/4 has norm 1/4. In any local realization the writer and reader cannot occupy disjoint intervals of the same chiral line. In a spacetime net, noncommutation would rule out spacelike separation. It allows null or timelike separation.')
end([('Internal clock',window(5)),('Marked arrows',mark(3)),('Local intervals',em(13))])


begin(7,'Arithmetic weights    /    Which part of the reader matters?','The first step and the next one',
      'An edge that cannot see the initial sign directly contributes to the actual reply. This makes a change in its placement relevant to the experiment.')
p('Write Δ<sub>D</sub>(<i>t</i>) for the plus probability minus the minus probability after two legs with final selection <i>D</i>. The input difference takes the value 2<i>a</i><sub>1</sub> on each orientation of <i>w</i>. It has norm at most 4<i>a</i><sub>1</sub> by the cross terms in the Kraus formula. Hence')
equation(r'|\Delta_D(t)-a_1 k_D t^2\,\mathrm{Re}\,\zeta_t|\leq 4a_1\mathcal{E}_D(t),'
         r'\qquad \mathrm{Re}\,\zeta_t\geq 1-2\omega^2t^2.',16)
p('The final inequality follows from the square average on page 5. Ratios to the full leading coefficient reduce to ψ(<i>D</i>)/ψ(<i>P</i>). The second step begins on <i>PF</i>. A point reached by one step from a point without a predecessor has one predecessor and lacks a second. Thus')
equation(r'F=P_{1/b}(1-P_{1/b^2}),\qquad \psi(PF)=\psi(P_bP_{1/b})-\psi(P_bP_{1/b}P_{1/b^2}).',16.8)
table([('Final source','State mass','Leading share','Signal floor'),
       ('P, full','0.40662799','100%','3.76 × 10⁻¹⁵'),
       ('E, written step','0.32868138','80.83098%','3.01 × 10⁻¹⁵'),
       ('PF, second step','0.06912639','16.99991%','5.20 × 10⁻¹⁶'),
       ('P − E, all later steps','0.07794660','19.16902%','6.12 × 10⁻¹⁶')],
      [149,103,112,U-364],row=22)
p('Masses and shares are rounded. The last column bounds the magnitude at <i>t</i> = 0.002 per leg. All four differences are negative. The last row includes the second step. No practical sensitivity is assumed.')
heading('Verify the masses directly')
p('Set <i>v</i> = 1/<i>x</i>. For a finite list including the identity split the <i>v</i> axis at every multiple of each label <i>q</i> = <i>a</i>/<i>d</i> in lowest terms. Require <i>v</i> at least the largest label. On each open cell put <i>j</i> = floor(<i>v</i>/<i>q</i>). The finite component must be a multiple of <i>dL</i><sub>j</sub>/gcd(<i>a</i>, <i>L</i><sub>j</sub>).')
p('Take the least common multiple of these constraints. Divide log of the endpoint ratio by that integer and by <i>Z</i>. Summing through shell 64 with the tail on page 17 gives the table. The three nonidentity labels are necessary for the second step.')
end([('Domain integrals',front(9)),('Original response',prior(9)),('Local source test',prior(3))])


begin(8,'Positive result    /    Conditional expectation','A reader that belongs to the writer',
      'The arithmetic state picks a unique reduction to the writing algebra. One can also match the two original probabilities exactly with a calibrated reader in that same algebra.')
heading('The canonical reduction')
p('The internal modular action rotates <i>T</i> and fixes <i>E</i> and <i>F</i>. Takesaki’s theorem gives a unique normal ψ-preserving conditional expectation onto the writer algebra. On the original reader this is')
equation(r'\mathbb{E}_{\mathcal{W}}^\psi(B)=\frac{1}{2}+\frac{T+T^*}{4}=\frac{1}{2}+C_E.',18)
p('Indeed the compression to <i>S</i> is already in the writer algebra. Its cross terms with 1 − <i>S</i> disappear by bimodularity, and the centered part on the complement has zero diagonal expectation. The two internal phase settings of this reduced reader generate exactly the writer algebra.')
p('There is also an exact simulation at the input. Apply the expectation to the entire effect 1/2 + <i>Z</i><sub>t</sub>(<i>P</i>). This preserves probabilities for every initial channel with Kraus operators in the writer algebra, by bimodularity and state preservation. It computes the statistics of a specified protocol. It does not execute the intermediate reset.')
heading('Keep both legs and change only the final readout')
p('The average of ψ<sub>+</sub> and ψ<sub>−</sub> is diagonal. Page 4 makes both mean probabilities exactly 1/2, for the full and the reduced readout, at every duration. Matching their differences therefore suffices. At fixed <i>t</i> use')
equation(r'B_{\rm match}=\frac{1}{2}+g(t)C_E,\qquad g(t)=\Delta_P(t)/\Delta_E(t).',17.6)
p('This is an effect for |<i>g</i>| ≤ 2 because <i>T</i> is a matrix unit. A single gain then works for both signs, with no access to the sign during detection. The ratio tends to 1.2371494 as the durations shrink. At 0.002 the certified interval is 1.14 &lt; <i>g</i> &lt; 1.34. Exact agreement uses the exact ratio.')
note('Why equality on the signs is a limited conclusion',
     'Apply the original sign preparation on PF instead of E and read immediately. The full effect has contrast cd ψ(PF), about 0.03318. Every matched effect above has zero contrast on that control. The reduced reader is intrinsic once the writer is specified. Calibration requires response data.',True)
end([('Takesaki (1972)',takesaki),('Arithmetic state',window(6)),('Channel definition',prior(3)),('Two legs',prior(8))])


begin(9,'Completion    /    A criterion using possible writings','Which writes would recover every read?',
      'The full reader can be reconstructed from a family of writing operations indexed by the number of consecutive predecessors. This gives a sufficient localization test at each resolution.')
p('Let <i>D</i><sub>j</sub> denote the position projection with at least <i>j</i> consecutive predecessors. The layer <i>A</i><sub>j</sub> has exactly <i>j</i>. Define')
equation(r'D_0=1,\quad D_j=w^j(w^*)^j=\prod_{i=1}^j P_{b^{-i}},\quad'
         r'A_j=D_j-D_{j+1},\qquad T_j=wA_j.',16.5)
p('A step increases the count by one, so <i>T</i><sub>j</sub> has source <i>PA</i><sub>j</sub> and range <i>A</i><sub>j+1</sub>. In particular <i>T</i><sub>0</sub> = <i>T</i>. The common domain of infinitely many predecessors is null by the bound on page 10. Consequently')
equation(r'w=\sum_{j\geq 0} T_j\quad\mathrm{strongly},\qquad'
         r'\mathrm{vN}(1,T_0,T_1,\ldots)=\mathcal{R}.',17.3)
p('The sum and adjoint sum converge strongly by orthogonality of their respective source and range projections. Each term is already in the reader history by its formula. At any given cut, inclusion of all the layer writers in its algebra is therefore equivalent to inclusion of the full internally rotated reader. Apply the same argument at each stage to the corresponding transported operators.')
heading('Why every finite list misses a full norm contribution')
p('Let <i>N</i> ≥ 1. Even grant every diagonal record along with the first <i>N</i> transitions. Consider the diagonal unitary and the omitted forward steps')
equation(r'Z_N^{\rm par}=\sum_{j\geq0}(-1)^{\max(0,j-N)} A_j,\qquad W_N=wD_N.',17)
p('It commutes with the granted algebra and conjugates <i>W</i><sub>N</sub> to its negative. The omitted centered part (<i>W</i><sub>N</sub> + <i>W</i><sub>N</sub>*)/4 has norm 1/2. Indeed there are arbitrarily long chains. Choose a small real interval allowing every forward step in a prescribed finite list and intersect the finitely many divisibility conditions. This has positive measure. Start the test at least <i>N</i> steps along it, restricting to one starting layer of positive mass.')
p('Successive images of a unit vector there are orthonormal. On <i>m</i> consecutive sites the compression has top eigenvalue cos(π/(<i>m</i> + 1))/2. Taking the limit gives the norm. Subtracting the parity conjugate thus bounds the distance of <i>B</i> from the granted algebra below by 1/2. The scalar 1/2 attains it.')
end([('Partial arrows',mark(3)),('Finite domains',front(9)),('Position reconstruction',detect(13))])


begin(10,'Finite precision    /    An estimate for the actual preparations','Eleven layers suffice for this experiment',
      'The omitted part is large in norm. Its probability is tiny on the prepared states, uniformly in the duration of both legs. These are exact state-dependent estimates for the arithmetic window.')
p('Truncate the final reader by keeping the first <i>N</i> transitions in the sum for <i>w</i>. The resulting effect is still positive and at most one. In trace square norm the omitted part has squared size τ(<i>PD</i><sub>N</sub>)/8 by the two distinct degrees. The partial shift through <i>N</i> consecutive steps has the same trace on its source and range. Its source requires <i>x</i> ≤ <i>b</i><super>−N</super>, and the denominator 2<super>N</super> must divide the finite input. Thus')
equation(r'\tau(PD_N)\leq\tau(D_N)\leq\frac{1}{V}\min\left\{3^{-N},'
         r'\frac{b^{-N}}{L_{\lfloor b^N\rfloor}}\right\}=:h_N^*.',17)
p('The second bound uses the divisibility in the starting shell. Let <i>d</i><sub>ψ</sub> be the trace square norm of the density of ψ. Its square is <i>V</i>Σ(1/<i>L</i><sub>j</sub>)/<i>Z</i>², summing from one, by integrating 1/<i>x</i>² on each shell. A two-Kraus channel with contractions costs at most a factor two in this norm. The initial product density has norm at most 8<i>d</i><sub>ψ</sub>².')
p('Each leg preserves trace square norm. Taking a marginal is contractive for the normalized trace. The fresh states multiply the norm by at most 2<i>d</i><sub>ψ</sub>². Cauchy-Schwarz now gives the following bounds for each sign.')
equation(r'|p_{\pm}-p_{\pm}^{(N)}|\leq 16d_\psi^4\sqrt{h_N^*/8}.',17.3)
table([('Layers','Starting shell at least','One probability','Sign contrast')]+
      [(r['layers'],r['depth'],f"{float(r['one_probability']):.4g}",f"{float(r['two_sign_contrast']):.4g}") for r in data('layers') if 7<=int(r['layers'])<=12],
      [75,148,142,U-365],row=19)
p('Entries show rounded upper estimates. At eleven layers the contrast error is below 7.28 × 10<super>−19</super>, under 0.02% of the certified full contrast at 0.002. This counts selected transitions. The precision, shared tensor cost and null energy of implementing those transitions are separate quantities.')
end([('Shell cutoff',window(6)),('Window bounds',front(9)),('Reset definition',prior(8))])
c.save()
with fitz.open(tmp/'body.pdf') as pdf:
    for pg,rect,data in formulas:
        with fitz.open(stream=data,filetype='pdf') as src:
            pdf[pg].show_pdf_page(rect,src,0)
    pdf.save('record-region.pdf',garbage=4,deflate=True,use_objstms=1)
with fitz.open('record-region.pdf') as pdf:
    for pg in pdf:
        assert len(pg.get_links())>=3 and '\ufffd' not in pg.get_text()
        assert all(ch[1] for span in pg.get_texttrace() for ch in span['chars']),pg.number+1
scratch.cleanup()
