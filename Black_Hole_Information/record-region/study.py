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
       ('Same physical event','One null coordinate leaves another free','16-18')],
      [148,296,U-444],right=[2],row=22)
p('The calculation uses the earlier interacting modular state and its independent sign preparations. The interval results use the selected continuous current representation. These are distinct clocks. Their identification as one physical evolution remains unproved.')
end([('Return experiment',prior(8)),('History inclusion',cut(3)),('Current net',em(12)),('Placed apparatus',detect(20))])


begin(2,'Setup    /    Which modular inclusions?','Keep three clocks separate',
      'An internal arithmetic phase, the duration of the interaction and an ambient dilation all carry time parameters. The distinction matters when deciding what the experiment measures.')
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
p('This remains true of the returned observable as an input effect for every 0 &lt; <i>t</i> ≤ 0.002. Commute <i>E</i> through the normalized formula on page 5. The leading part has commutator norm |ζ<sub>t</sub>|/4. Commuting with a projection costs at most the operator norm of the error, by the two off-diagonal blocks. The remaining commutator norm exceeds 0.2411. This is a statement about the pullback of a process to the initial arm, distinct from the location of its last detector.')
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


begin(11,'Interval localization    /    Use the observed algebras','What a history inclusion knows',
      'Grant the continuous marked current net, its vacuum Ω and its local realization of the arithmetic product. This is more structure than the original recurrent modular state supplies.')
p('Let <i>M</i><sub>x</sub> be the right half-line algebra with endpoint <i>x</i>. The interval algebra and ambient origin flow are')
equation(r'\mathcal{A}(a,b)=M_a\cap M_b^\prime,\qquad V_s=\Delta_{M_0,\Omega}^{-is/(2\pi)},'
         r'\qquad V_s M_a V_s^*=M_{e^s a}.',16.5)
p('Here the endpoints are real coordinates on one line. Disjoint intervals commute. We call a read localized when its effect belongs to the interval algebra and a write localized when the specified Kraus operators belong. For a channel extended to all bounded operators, localization also follows if its Heisenberg action fixes that algebra’s entire commutant pointwise.')
p('Indeed for any such fixed <i>X</i>, the sum over Kraus operators of [<i>X</i>,<i>K</i>]*[<i>X</i>,<i>K</i>] is zero by expansion, using that the products and adjoints are fixed as well. Each Kraus operator then belongs to the double commutant. A channel specified only on the arithmetic factor does not fix such an extension.')
heading('Retain every ordered history')
p('For a placed probe algebra <i>C</i> inside a bounded positive interval, keep its contracting past and its entire orbit. The earlier second-cut construction uses')
equation(r'C_s=V_s C V_s^*,\quad \mathcal{O}_C=\bigvee_{s\in\mathbb{R}} C_s,\quad'
         r'\mathcal{P}_C=\bigvee_{s\leq0} C_s,\quad N_C=\mathcal{O}_C\cap\mathcal{P}_C^\prime.',16)
p('On the observed vacuum space this gives a standard half-sided inclusion under the exterior cyclicity hypothesis of the earlier proof. A right half-line beyond the interval supplies that witness. The construction can be performed separately for the write, the read, their union and the reset probes.')
note('An invariance to test',
     'Any unitary fixing Ω and commuting with the common dilation takes all these histories, their relative commutants and the resulting inclusions to unitarily equivalent ones. Indeed it takes each Tomita operator to the corresponding conjugate on its defining core. This also transports the translations those inclusions reconstruct. Agreement with a separately marked family of cuts is a different condition.')
end([('Current intervals',em(13)),('Observed history',cut(3)),('Reconstructed translations',cut(4)),('Inclusion theorem',az)])


begin(12,'Counterexample    /    Keep every history probability','A different location for part of the read',
      'A second current channel within the placement of arm one can carry the sign of the later transitions. It requires no change to the arithmetic inputs, the exchange or the logical site labels.')
p('Use a faithful normal realization of the three arithmetic arms in an interval <i>I</i> with vacuum law ψ, τ, ψ. Use an independent current channel with local anticommuting self-adjoint unitaries <i>Z</i> and <i>X</i> in the same interval. For example use two Pauli operators in a local oscillator. This is an allowed enlargement of the placement. Each arithmetic arm still represents its own tensor factor.')
p('Take the parity of page 9 with <i>N</i> = 1. Write <i>J</i> for the position projection onto its negative sign and conjugate the entire arithmetic representation by')
equation(r'U=(1-J)\otimes 1+J\otimes Z,\qquad \pi(A)=U(A\otimes 1)U^*.',17)
p('The vacuum restriction is unchanged. The cross terms have zero arithmetic expectation since <i>J</i> commutes with the product density. This conjugation is confined to the first arm and its independent channel. It fixes the writer, all position tests and the two other arms. It gives')
equation(r'\pi(B)=\left(\frac{1}{2}+C_E\right)\otimes 1+C_{P-E}\otimes Z.',18)
p('The choice of parity makes the two ends of the first edge carry equal signs. They differ on each successive edge. Place a second realization by dilating only the additional channel by a factor four. Its unitary fixes the vacuum, preserves the origin algebra and commutes with the full dilation. Now <i>Z</i> and <i>X</i> lie in 4<i>I</i>.')
top=y
bar(M,top,U,119,faint)
def strip_interval(a,b,t,col):
    bar(M+137+a*73,t,73*(b-a),11,col)
for j,st in enumerate(['Writer in either case','Sign, first realization','Sign, second realization']):
    t=top+18+23*j
    text(M+10,t+9,st,'Sans',9.1,ink)
    strip_interval(.875,1.125,t,teal) if j<2 else strip_interval(3.5,4.5,t,orange)
segment(M+137,top+85,R-17,top+85,grey)
for j in range(5):
    x=M+137+73*j
    segment(x,top+83,x,top+89,grey)
    text(x,top+102,str(j),'Sans',8,grey,'center')
y+=131
p('The picture takes <i>I</i> = (7/8, 9/8). The same unitary works at every resolution, so even joint histories across resolutions agree. This uses one fixed dilation origin.')
heading('Can an existing arm carry the sign?')
p('Yes, if a joint placement of the logical factors is allowed. Use <i>Z</i> equal to the sign of the leading nonzero 3-adic digit on arm three, with 1 positive and 2 negative. It commutes with all square dilations, including the third-arm writing step. Use the same controlled unitary inside the original three factors. Being diagonal, it preserves both the product law and the trace.')
end([('Local realization',detect(20)),('Independent channels',em(17)),('Third-arm sign',origin(3)),('Origin ambiguity',cut(14))])


begin(13,'Counterexample    /    What can an exterior test detect?','A sharp obstruction to joint localization',
      'All the operations transform together, including the exchange and the replacement maps on the encoded factors. The two placements differ in their relation to a fixed surrounding interval algebra.')
p('Write π<sub>4</sub> for the second placement and <i>X</i><sub>4</sub> for the displaced Pauli operator. Whenever an interval <i>J</i> misses 4<i>I</i>, operators in its algebra commute with <i>X</i><sub>4</sub>. The original read, however, obeys')
equation(r'\|[\pi_4(B),X_4]\|=2\|C_{P-E}\|=1,\qquad'
         r'\mathrm{dist}(\pi_4(B),\mathcal{A}(J))=\frac{1}{2}.',16.3)
p('The lower bound follows by subtracting any local operator before taking the commutator. The scalar effect 1/2 gives the matching upper bound. The distant contribution also carries over 19% of the leading reply by page 7. Its role can be isolated further by using the projection <i>S</i> of page 6 as the control instead. Only the second edge then has a displaced factor, and the distance for intervals containing <i>I</i> but missing 4<i>I</i> is 1/4 by the same commutator and deletion of that edge.')
heading('Test the returned effect itself')
p('The centered input effect on page 5 transforms by the same representation. A constant phase on a forward step is removed by the internal modular action and leaves the tail norm unchanged. For the parity placement and intervals missing 4<i>I</i>, the triangle inequality gives')
equation(r'\mathrm{dist}\left(\frac{\pi_4(Z_t(P))}{k_Pt^2},\mathcal{A}(J)\right)'
         r'\geq\frac{|\zeta_t|}{2}-\frac{\mathcal{E}_P(t)}{|k_P|t^2}>0.4911'
         r'\quad (0<t\leq0.002).',15.3)
p('The error ratio increases under the displayed majorant on page 5. This bound is for the normalized effect. The physical probability difference of this example is tiny. The raw final reader has the full 1/2 distance without any normalization.')
p('In the third-arm version the two sign projections have equal trace by Haar symmetry. In the finite factor they are equivalent, so a partial isometry between them plus its adjoint supplies the anticommuting <i>X</i>. Dilate the ambient channels carrying arm three together. The same argument applies. This version changes the joint encoding of arms one and three. It is not a product map on those sites or an assertion that ATG implements such a map at zero cost.')
note('Where the equivalence ends',
     'As I shrinks around 1, the sign shrinks around 4. No interval shrinking around 1 contains the full read. Conjugation preserves the internal inclusions and joint vacuum laws of the observed histories. It moves nonzero ambient cuts on the second current. Comparing those cuts with the record would detect the change. This is an algebraic placement, with no claim of a physically instantaneous implementation at separated sites.',True)
end([('Placement choices',detect(22)),('Support test',em(13)),('Compared cuts',cut(5)),('Operational ambiguity',prior(12))])


begin(14,'Resolution    /    A fixed record at a positive coordinate','The history itself forbids a point limit',
      'A new implementation at every scale is a different requirement from localizing one unchanged record more precisely. The ambient dilation history gives a test using only two-point functions.')
p('Keep the vacuum representation of page 11. With <i>T</i> the first writing step define the observed commutator')
equation(r'f(s)=\langle\Omega,[T^*,V_s T V_s^*]\Omega\rangle,\qquad'
         r'f(0)=e(1-b^{-1})>0.',17)
p('The value at zero uses ψ(<i>F</i>) = <i>e</i>/<i>b</i>. By continuity the function remains nonzero on an open neighborhood of zero. Suppose the writer belongs to the interval (α, β) with 0 &lt; α &lt; β. When |<i>s</i>| is at least log(β/α) the two open intervals are disjoint and the commutator vanishes. Consequently')
equation(r'\log(\beta/\alpha)\ \geq\ \sup\{|s|: f(s)\ne0\}\ >0.',17.5)
p('This bound depends only on the fixed observed history. Even different embeddings that preserve that history cannot shrink the log width to zero. The same obstruction applies to a common interval for writing, reading and intermediate operations since it already contains the writer.')
heading('Which clock must broaden?')
p('Normalize <i>v</i> = <i>T</i>Ω/√<i>e</i>. Write <i>V</i><sub>s</sub> = exp(<i>isK</i><sub>amb</sub>) and put <i>L</i> = log(β/α). Commutation at that shift gives')
equation(r'e\,|\langle v,V_L v\rangle|=|\langle T^*\Omega,V_{-L}T^*\Omega\rangle|\leq e/b.',17)
p('For any real frequency γ, the spectral theorem and |1 − exp(<i>ix</i>)| ≤ |<i>x</i>| then imply')
equation(r'L\,\langle |K_{\rm amb}-\gamma|\rangle_v\ \geq\ 1-b^{-1}=1/3.',17.6)
p('Thus a sharp internal frequency of the writer cannot be its entire ambient dilation spectrum. The bound allows infinite absolute moment. It applies also to a new family of writers having the same arithmetic weights at every resolution.')
note('Two limiting procedures',
     'The intervals (ε, 2ε) shrink in ordinary length towards the origin while keeping log width log 2. Intervals shrinking to a fixed positive point have vanishing log width. They require new histories. No conclusion about the location of a physical origin follows from either limit.')
end([('Affine action',em(11)),('Dilation overlap',front(13)),('State weights',window(6)),('External clock',detect(21))])


begin(15,'Positive energy    /    A lower bound for the sign channels','How much does shrinking cost?',
      'Now use the positive translation generator of the selected current, with no conversion to physical joules. The localization of the writer by itself gives a bound for the full nonselective preparation.')
p('Let the writer be localized in an interval of length ℓ. Put <i>U</i>(<i>a</i>) = exp(<i>iaP</i><sub>+</sub>) and let μ and ν<sub>*</sub> be the spectral measures of <i>P</i><sub>+</sub> in <i>T</i>Ω and <i>T</i>*Ω, of masses <i>e</i> and <i>e</i>/<i>b</i>. The only invariant vectors are vacuum multiples by positivity of one-particle momentum on the Fock space. Both measures have zero atom at zero because ψ(<i>T</i>) = 0.')
equation(r'h(a)=\langle\Omega,[T^*,U(a)TU(a)^*]\Omega\rangle'
         r'=\int e^{iap}\,d\mu(p)-\int e^{-iap}\,d\nu_*(p).',15.6)
p('This continuous function vanishes for |<i>a</i>| ≥ ℓ. Its inverse Fourier transform <i>g</i> with factor 1/(2π) is a continuous density for the signed measure. Positive energy gives <i>g</i> ≥ 0 on the positive side and <i>g</i> ≤ 0 on the negative side. Thus <i>g</i>(0) = 0. Integrating |<i>a h</i>(<i>a</i>)| yields')
equation(r'0\leq g(p)\leq A p\quad(p>0),\qquad A=e(1+1/b)\ell^2/(2\pi).',17)
p('The smallest first moment under this envelope and mass <i>e</i> is obtained by filling the envelope from zero to <i>p</i><sub>0</sub> = √(2<i>e</i>/<i>A</i>). Indeed subtract this candidate from <i>g</i> on the positive side and integrate against <i>p</i> − <i>p</i><sub>0</sub>. The integrand is nonnegative and the masses cancel. Hence')
equation(r'\ell\int p\,d\mu(p)\geq \ell\,\frac{2ep_0}{3}'
         r'=\frac{4e}{3}\sqrt{\frac{\pi}{1+1/b}}.',17.6)
p('There is also a qualitative conclusion without any finite energy assumption. The value <i>h</i>(0) = <i>e</i>(1 − 1/<i>b</i>) is positive. A fixed writer with this continuous translation history cannot occupy intervals of lengths tending to zero, even at the origin. A sequence of compressed copies changes that history.')
heading('Average both signs and keep both Kraus branches')
p('The average output density in the ambient vacuum representation is the sum of vector densities for <i>cE</i>Ω, <i>dT</i>Ω and (1 − <i>E</i>)Ω. Drop the two other nonnegative energies. The argument also works with infinite energies by monotone spectral truncation.')
equation(r'\ell\,\overline{E}_+\ \geq\ \frac{4d^2 e}{3}\sqrt{\frac{\pi}{1+1/b}}>0.38507.',19)
p('This is a necessary condition for these Kraus preparations in the current net. It supplies neither a finite-energy construction nor an ATG tensor-height estimate. It gives no physical entropy coefficient.')
end([('Positive generator',em(14)),('Current locality',em(13)),('Null information bound',bound(2)),('Branch costs',cut(6))])


begin(16,'Spacetime check    /    Even if the entire reader is local','Two null coordinates can disagree',
      'Suppose a stronger construction has already located every transition on one marked line. There is still a physical ambiguity, even when the second light direction has its own local algebras.')
p('As an identification test take a product of two vacuum current nets in two spacetime dimensions. Put <i>u</i> = <i>T</i> − <i>X</i> and <i>v</i> = <i>T</i> + <i>X</i>. Write the double-cone algebra as a von Neumann tensor product.')
equation(r'\mathcal{D}(I,J)=\mathcal{A}_u(I)\,\otimes\,\mathcal{B}_v(J).',18)
p('Spacelike separated double cones have disjoint projections on both lines, hence commute. The two vacuum modular groups on product wedges factorize by the tensor product Tomita operator. An arithmetic operation <i>A</i> on the first line alone belongs, as <i>A</i> tensored with the identity, to every such double cone with the same <i>I</i>. This statement holds with the net, all its cuts and the arithmetic operations fixed.')
heading('Apply this to a return')
p('Use shrinking copies of the placed apparatus on the first line. On the second line one may choose a common small interval for every operation or different intervals ordered along the other null direction. Both assignments admit the same operators. Even all wedge clocks give identical data on these fixed operators. Their membership establishes no unique site for a physical intervention.')
equation(r'(u,v)=(1,-4)\ \longrightarrow\ (1,-2)\ \longrightarrow\ (1,-1).',17.6)
p('In the limit these assignments can connect distinct events at fixed <i>u</i> with total inertial time 3/2, in light speed units. Factorization is an example of missing location information. It gives no microscopic model of moving laboratories or local reset hardware. This ambiguity is different from page 13, where even membership in a small joint interval failed.')
heading('A test sensitive to both directions')
p('In this product model take normal slices over the first line of the write and read algebras. If some pair of slices fails to commute, their possible second intervals must overlap. Indeed the slices belong to the respective second interval algebras. Repeat with the two lines exchanged. At shrinking widths the two coordinate differences must then tend to zero if limits exist.')
note('What the example lacks',
     'All second-line slices in the displayed realization are scalar. Obtaining noncommuting slices from the actual interaction in both directions would remove this freedom. In higher dimension one must also separate transverse locations.',True)
end([('Null transport',prior(11)),('Logical return',prior(12)),('Two translations',paired(2)),('Transverse offsets',paired(11))])


begin(17,'Checks    /    Infinite estimates and finite diagnostics','What was checked independently?',
      'The constants use rational enclosures of the arithmetic window. The matrix calculation checks the operator formulas on a different finite system. The localization arguments are analytic.')
heading('Control the discarded shells and labels')
p('Every binomial coefficient in row <i>m</i> divides <i>L</i><sub>m</sub> by the prime valuation formula. Thus <i>L</i><sub>m</sub> ≥ 2<super>m</super>/(<i>m</i> + 1). After shell 64 the unnormalized state mass is at most 2<super>−63</super> and the omitted sum of reciprocals of the least common multiples is at most 67/2<super>64</super>. The latter bound gives 16<i>d</i><sub>ψ</sub><super>4</super> &lt; 21.087 on page 10.')
p('Use the logarithm series for twice the inverse hyperbolic tangent of the difference of endpoints divided by their sum. Its argument is at most 1/3. Summing 28 positive terms with integer rounding at 24 decimal places and adding 29 last units encloses the logarithm. The grid on page 7 also checks the source and two-label integrals against the earlier shell algorithm.')
p('For a reduced ratio <i>a</i>/<i>d</i> greater than one, source divisibility by <i>d</i> and real width at most <i>d</i>/<i>a</i> give <i>h</i> ≤ 1/(<i>Va</i>). Apply this also to its square. Summing over numerators above 32 gives a tail of at most 1/(<i>V</i>³ · 32²) for twice the sum of weights. Combining the 323 smaller ratios gives the bound on page 2.')
heading('An independent operator calculation')
p('Use labels 1, 3/2, 9/4, 27/8, 2 and 3 on each of the first two arms and their squares on the third. The reference densities are proportional to their reciprocal labels on one and three, uniform on two. Use the cube of the fraction of admissible sources for each exchange weight. Evolve all 216 states by matrix exponentiation.')
table([('Leg duration','Norm of returned part','Normalized error','Other degrees')]+
      [(r['leg'],f"{float(r['norm']):.5g}",f"{float(r['normalized_remainder']):.5g}",f"{float(r['leakage']):.3g}") for r in data('matrix') if r['leg'] in ('0.002','0.08','0.5','2','10')],
      [99,158,122,U-379],row=19)
p('The normalized error compares the operator divided by its model-specific coefficient and duration squared with the phased quadrature on page 5. The forward density calculation with partial trace agrees with the backward calculation within 2 × 10<super>−13</super> in absolute contrast. This finite tolerance is not used to certify the smaller arithmetic probabilities.')
end([('Earlier arithmetic checks',front(9)),('Arithmetic inputs',window(6)),('Two-leg comparison',prior(9))])


begin(18,'Conclusion    /    What the next experiment must resolve','A record and a location',
      'Persistence of information, equality of two sign probabilities and localization of a complete physical operation have different experimental tests.')
table([('Available data','Conclusion','Pages'),
       ('Internal modular history','The full reader contains the writer','4-6'),
       ('A fixed sign experiment','A reduced reader can match the reply','7-8'),
       ('All layer writers','The full reader follows by strong closure','9'),
       ('Eleven layer writers','Small error on the prepared probabilities','10'),
       ('Origin and probe histories','The exterior sign can move undetected','11-13'),
       ('A fixed ambient history','No shrinking at a positive coordinate','14'),
       ('Positive current translations','Mean null energy grows at least as 1/ℓ','15'),
       ('One localized null line','The second coordinate can remain free','16')],
      [167,278,U-445],right=[2],row=22)
heading('What would give a common region throughout the return?')
p('In the two-line test of page 16 suppose each write and read is already confined to intervals with widths tending to zero. If their slices fail to commute separately on both lines at each stage, the separations of their centers are bounded by the sums of the respective half-widths. For uniform width bounds the conclusion is uniform through the stages. With contractive slices, a commutator norm above 4ε also excludes disjoint contractive approximations within ε on either side.')
p('To use a short reply to identify events on different records, the stage locations must approach their limiting positions continuously as the durations shrink. If influence respects a closed antisymmetric causal order, the two legs then give both orders in the limit and force equality. The prepared sign probabilities alone establish none of these physical placement hypotheses.')
note('Next question',
     'Can one interaction of the original arithmetic records make both complementary null algebras act nontrivially on the same written transition, with a measurable lower bound on the commutators of the two pairs of slices as the resolution increases?')
p('The present bounds use a chosen interacting state, explicit resets, a selected current limit and, for the counterexample, either an independent channel or a joint encoding. They impose no new postulate on ATG. In particular the null energy cost cannot yet be read as a physical energy-radius product.')
end([('Reciprocal inference',prior(10)),('Complementary cuts',paired(4)),('Three-dimensional issue',origin(9)),('Energy comparison',cut(7))])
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
