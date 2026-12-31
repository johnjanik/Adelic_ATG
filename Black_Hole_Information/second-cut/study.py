from pathlib import Path
from math import log10
import csv, tempfile
scratch=tempfile.TemporaryDirectory(prefix='atg-second-')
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
c.setTitle("A second cut from the same probes")
c.setAuthor("Adelic ATG · black hole information")
c.setSubject('Modular histories, the arithmetic current and the physical energy bound')
M=48; R=W-M; U=R-M
ink='#142D42'; teal='#096B63'; orange='#97411F'; grey='#435E70';line='#C9DAD9';pale='#EDF6F4';faint='#F5F7F9';light='#F9EFE8'
formulas=[]
revision='b99dee346d47184f336fda219f60844512b902a7'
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
    text(R,36,'SECOND CUT    /   %02d  OF  18'%i,'SB',8.1,grey,'right')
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
    text(M,807,'Adelic ATG   /   A second cut from the same probes','Sans',8.1,grey)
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

origin=lambda pg:note_link('common-origin',pg)
front=lambda pg:note_link('fronts',pg)
az='https://arxiv.org/abs/math/0412061'
take='https://doi.org/10.1016/0022-1236(72)90004-3'
araki='https://doi.org/10.2977/prims/1195191148'

begin(1,'Result    /    A calibration using one given clock','A second cut from the same probes',
      'Once the arithmetic apparatus is placed in a bounded interval of the continuous null theory, its modular history determines a second cut on the sector it can observe.')
note('Construction',
     'Keep the original probe algebra and the vacuum flow at the origin. Generate one algebra from the probes at all modular times and another from the times that contract the probes towards the origin. Inside the first algebra take everything commuting with the second. This gives the desired exterior.')
equation(r'{\cal A}=\bigvee_{s\in\mathbb{R}}C_s,\qquad'
         r'{\cal P}=\bigvee_{s\leq0} C_s,\qquad N={\cal A}\cap{\cal P}^\prime.',17.5)
p('This uses no translated copy. For the placed three-arm exchange, the inclusion of <i>N</i> is proper and standard. The modular clocks recover a positive translation with this separation as unit. Both senders give nonzero contrast at alignment and zero after a unit step.')
heading('What is calibrated?')
table([('Question','Result','Pages'),
       ('Can the apparatus supply a cut?','Yes, on its observed sector','2-4'),
       ('What does its energy measure?','A comparison by algebra inclusion','5-7'),
       ('Can a single binary probe suffice?','Exact recovery for the current pulse','8-13'),
       ('Does localization fix the marked motion?','There is a residual phase freedom','14-15'),
       ('What would remove this freedom?','A rigid displacement of the same pulse','16'),
       ('Can finite statistics certify the cut?','Instability under weak late signals','17-18')],
       [216,230,U-446],right=[2],row=23)
p('For the polynomial detector used in the preceding study the construction gives exactly the marked cut at 2 on its current line. The sign of the response and both edges of its dilation scan are calculable. A different localized realization can reproduce every history correlation while assigning a different marked energy.')
note('Physical scope',
     'A physical upper bound follows when the relevant probes have a calibrated exterior. The finite arithmetic corner by itself does not select the continuous preparation, its placement or a physical standard of length. Those distinctions matter for the Bekenstein question.',True)
end([('Previous question',origin(19)),('Arithmetic apparatus',front(5)),('Continuous net',em(12)),('Half-sided inclusions',az)])


begin(2,'Inputs    /    What is already available?','Keep the apparatus and the origin',
      'Separate the arithmetic state internal to the device from the vacuum flow of its surroundings. Only the latter is used to move the probes in this construction.')
p('Use the continuous representation of marked logarithmic fluctuations. Write <i>M</i> for its right half-line at the origin, Ω for the vacuum and <i>M</i><sub>b</sub> for the right half-line at <i>b</i> in the reference construction. Set')
equation(r'V_s=\Delta_{M,\Omega}^{-is/(2\pi)},\qquad'
         r'V_s M_b V_s^*=M_{e^s b},\qquad C_s=V_s C V_s^*.',16.7)
p('Thus negative <i>s</i> contracts positive coordinates. The exact input is a bounded probe algebra <i>C</i> in <i>M</i>, the vacuum law and its orbit under this one group. Products at different times are retained. Repeated measurement of a single marginal probability would give only a constant by vacuum invariance.')
heading('The original two senders and one receiver')
p('In the arithmetic window let <i>w</i><sub>q</sub> be the compressed rational arrow, <i>P</i><sub>q</sub> its source and <i>h</i><sub>q</sub> the trace of that source. Use the arithmetic, trace and arithmetic states on the three arms. The earlier experiment has')
equation(r'J_q=w_q\otimes w_q\otimes w_{1/q^2},\qquad'
         r'G=\sum_{q>1}h_q^2h_{q^2}(J_q+J_q^*),\qquad'
         r'B=e^{8iG}P_2^{(1)}e^{-8iG}.',15.3)
p('Arm two uses <i>q</i> = 3/2 and arm three uses <i>q</i> = 9/4. Each source has Kraus operators <i>w</i><sub>q</sub> and 1 − <i>P</i><sub>q</sub>. Use the von Neumann algebra generated by the receiver and these operators in the local realization of the earlier apparatus. The recorded changes in the probability of <i>B</i> obey')
equation(r'\Delta_2>9\times 10^{-6},\qquad\Delta_3<-19\times 10^{-6}.',16)
p('The established embedding places this entire algebra in the interval (0,1). This supplies the witness on page 3. In particular the energy comparison on page 5 bounds the recovered generator by the marked generator on observed vectors of finite marked energy. Neither this endpoint nor the translation moving it is used to define the two algebras on page 1.')
note('What changed from the earlier construction',
     'The earlier propagation study generated each observed half-line by taking all translated and dilated copies of the interaction. Here one placed copy and its dilations suffice. The original corner with its recurrent clock does not by itself furnish these data.')
end([('Device and signs',front(5)),('Earlier half-lines',front(10)),('Interval embedding',detect(20)),('Finite corner',em(3))])


begin(3,'Theorem    /    Recover an exterior without translating','The past determines a second algebra',
      'Assume the vacuum is cyclic and separating for M. Let C be a nontrivial probe algebra in M. Suppose there is an exterior algebra W contained in M with cyclic vacuum, commuting with every past copy of C.')
p('This exterior is a witness for the proof. In the selected current net any placement <i>C</i> inside the interval (0,<i>b</i>) has the witness <i>W</i> = <i>M</i><sub>b</sub>. Indeed a contraction of the probe has endpoint at most <i>b</i>. No gap from zero is needed.')
equation(r'{\cal H}_*=\overline{{\cal A}\Omega},\qquad'
         r'{\cal A}=\bigvee_{s\in\mathbb{R}} C_s,\quad'
         r'{\cal P}=\bigvee_{s\leq0} C_s,\quad N={\cal A}\cap{\cal P}^\prime.',16.5)
heading('The observed vacuum flow')
p('The algebra of all copies is invariant under the origin modular group. By Takesaki’s theorem there is a vacuum-preserving conditional expectation <i>E</i> from <i>M</i> onto that algebra. On vectors <i>E</i>(<i>x</i>)Ω is the projection of <i>x</i>Ω onto the observed space. There the vacuum is cyclic and separating, and the observed modular group is the restriction of the original one.')
heading('Both sides of the new cut have cyclic vacuum')
p('The past algebra is cyclic on the observed space. To see this, take a finite word <i>X</i> in arbitrary copies. For sufficiently negative <i>s</i> its translated word lies in the past. A vector perpendicular to the past vacuum vectors then has zero matrix element against <i>V</i><sub>s</sub><i>X</i>Ω on a half-line of parameters.')
p('Since <i>X</i>Ω belongs to the domain of the square root of the modular operator, this function is the continuous boundary value of a strip-analytic function. Reflection across a zero interval gives zero everywhere. Put <i>s</i> = 0 and use density of the words. The same argument works for any fixed past threshold.')
p('For the other side take <i>x</i> in <i>W</i>. Bimodularity of <i>E</i> makes <i>E</i>(<i>x</i>) commute with the past. Thus <i>E</i>(<i>W</i>) lies in <i>N</i> and its vacuum vectors are dense by projection. Separation is inherited. Finally the relative commutant of <i>N</i> inside the observed algebra contains the past, hence also has cyclic vacuum.')
note('Standardness',
     'The vacuum is now cyclic and separating for the two nested algebras and cyclic for their relative commutant. No assumption that the entire ambient Hilbert space is observable was used.')
end([('Takesaki (1972)',take),('Modular restriction',em(2)),('Earlier cyclic sector',front(11)),('Interval cyclicity',em(12))])


begin(4,'Translation    /    A nonzero operational separation','A unit step turns off both signals',
      'The same effects and sending operations that witness transfer at alignment also witness the separation in the reconstructed net. Time here is still normalized by modular data.')
p('For <i>s</i> ≥ 0 the image of the past contains the past. Taking its commutant inside the invariant observed algebra gives')
equation(r'V_s N V_s^*\subseteq N\qquad(s\geq0).',16.6)
p('The inclusion is proper for the original apparatus. If <i>N</i> were the full observed algebra, the receiver would commute with each source operator. The nonselective source could then change no probability. This contradicts the two signs on page 2. In the selected current net a nonscalar probe alone suffices since the observed algebra is a factor. A central vector would be fixed by the modular dilation, whose only invariant vectors on this Fock space are multiples of the vacuum.')
heading('Apply the structure theorem for half-sided inclusions')
p('On the observed Hilbert space the inclusion theorem of Araki and Zsidó gives a strongly continuous group <i>T</i><sub>*</sub>(<i>t</i>) with positive generator <i>Q</i>, fixing Ω. In the convention of page 2 it obeys')
equation(r'T_*(1){\cal A}T_*(1)^*=N,\qquad V_sT_*(t)V_s^*=T_*(e^st).',16.4)
equation(r'V_s\,V_{N,s}^*=T_*(e^s-1),\qquad V_{N,s}=\Delta_{N,\Omega}^{-is/(2\pi)}.',16)
p('This formula and inverses determine the whole group, including the unit step at <i>s</i> = log 2. The normalization uses the chosen history endpoint. The construction gives no conversion to metres or seconds.')
heading('Test without changing either source')
p('Let <i>B</i>(<i>t</i>) be the translated receiver and <i>K</i><sub>j,l</sub> the two source operators of arm <i>j</i>. At all <i>t</i> ≥ 1 the receiver belongs to <i>N</i> and commutes with those operators. Therefore')
equation(r'F_j(t)=\sum_l\langle K_{j,l}\Omega,B(t)K_{j,l}\Omega\rangle-\langle\Omega,B(t)\Omega\rangle'
         r'=0\quad(t\geq1).',15.1)
p('At zero the contrasts are the nonzero ones on page 2. Continuity retains them at sufficiently short positive times. The unit step bounds the response range. It need not be its exact endpoint. The formula is an algebraic reconstruction, with no finite implementation price assigned.')
end([('Araki and Zsidó, Thm. 2.1',az),('Sign convention',em(3)),('Affine comparison',em(14)),('Sender bounds',front(5))])


begin(5,'Energy    /    A comparison by inclusion','An exterior gives an upper bound',
      'The recovered translation can differ from a reference translation. Inclusion still compares their quadratic forms. This also gives a version using only the probes at one time.')
p('Take <i>F</i> to be the past or just the probe algebra <i>C</i>. Assume a cyclic exterior <i>W</i> in <i>M</i> commutes with <i>F</i>. Set')
equation(r'N_F={\cal A}\cap F^\prime,\qquad \widetilde N_F=M\cap F^\prime,\qquad W\subseteq\widetilde N_F.',16)
p('By bimodularity the expectation on page 3 restricts to a vacuum expectation from the larger commutant onto the observed one. Cyclicity of <i>W</i> gives the same observed space, where the larger commutant’s modular operator restricts to that of the smaller one.')
heading('Order without subtracting infinite expectations')
p('For standard algebras <i>B</i> inside <i>D</i> on one space with the same vacuum, set')
equation(r'q(D,B)[v]=\frac{1}{2\pi}\int_0^\infty\!\langle v,[(\Delta_D+t)^{-1}-(\Delta_B+t)^{-1}]v\rangle\,dt.',15.6)
p('The Tomita operator for <i>B</i> is a restriction of that for <i>D</i>. Thus the modular form for <i>D</i> extends that for <i>B</i>. Resolvent order gives a nonnegative integrand. Nested differences add even at infinite cost, so on the observed space')
equation(r'0\leq q({\cal A},N_F)[v]=q(M,\widetilde N_F)[v]\leq q(M,W)[v].',16.5)
heading('For the past, the form is exactly the mean of Q')
p('With finite absolute log moments the integral is the mean of the outer minus inner full modular Hamiltonians divided by 2π. On smooth affine vectors page 4 gives the mean of <i>Q</i>. Hence the integral is at most that mean by Fatou. Indeed small smooth affine averages approximate every finite-energy vector also in energy norm by affine covariance.')
p('Conversely suppose the integral is finite. First take a vector smooth under the outer clock. The inner absolute log moment is then finite too. Subtract 1/(1 + <i>t</i>) in each resolvent mean. For <i>t</i> below 1 the negative part is bounded by 1, and above 1 the positive part by 1/(<i>t</i>(1 + <i>t</i>)). Thus the imaginary part of the product correlation on page 4 has derivative <i>q</i> at zero by differentiating the outer factor on the bra and the inner scalar correlation on the ket.')
p('Write this correlation as that of the positive translation in parameter <i>t</i> = exp(<i>s</i>) − 1. Average its imaginary part from 0 to <i>t</i> with factor 2/<i>t</i>². The spectral integrand 2(1 − cos(<i>tx</i>))/(<i>t</i>²<i>x</i>) is nonnegative and tends to <i>x</i>. Fatou bounds the mean of <i>Q</i> by <i>q</i>. For general vectors smooth by averaging <i>V</i><sub>s</sub> at small positive <i>s</i>. The form cannot increase since the inversely moved inner algebra contains the original one. Use convexity and lower semicontinuity of the energy.')
end([('Expectation theorem',take),('Generator identity',az),('Marked cuts',pair(4)),('Energy calibration',origin(10))])


begin(6,'Information    /    Include both branches','A bound for the actual operations',
      'The original senders are channels. One can bound communication to any joint receiver in the probe algebra while keeping the Kraus branches in the proof. All logarithms here are natural.')
p('Work on the observed space. Let <i>K</i> be one bounded branch in <i>C</i> with probability <i>p</i> on Ω. Discard zero branches. Put')
equation(r'v=K\Omega/\sqrt{p},\qquad c_K=\|K\|^2/p,\qquad D={\cal A}\ \mathrm{or}\ N_F^\prime.',15.6)
p('Both choices contain <i>C</i>. The following relative entropy estimate also works for nonfaithful branches. The right side is allowed to be infinite.')
equation(r'D_D(v\Vert\Omega)\leq-\langle v,\log\Delta_D\,v\rangle+\log c_K.',16)
heading('Relative Tomita comparison')
p('Let <i>e</i> be the support of the vector state of <i>v</i> in <i>D</i>. Then <i>eK</i> = <i>K</i> by separation. On vectors <i>xv</i> with <i>x</i> in <i>D</i>, the ordinary and relative Tomita operators satisfy')
equation(r'S_Dxv=K^*x^*\Omega/\sqrt{p},\qquad S_{\Omega|v,D}xv=e x^*\Omega,\qquad'
         r'\|S_Dxv\|^2\leq c_K\|S_{\Omega|v,D}xv\|^2.',14.8)
p('The ordinary resolvent in <i>v</i> is the supremum over <i>z</i> of twice the real part of its pairing with <i>v</i> minus <i>t</i> times its squared norm and minus the squared Tomita norm. Restrict to <i>z</i> = <i>xv</i>. This gives at least the resolvent for the relative modular operator multiplied by <i>c</i><sub>K</sub> inside the inverse. The perpendicular complement of the relative core closure contributes no gain.')
p('Integrate the logarithm formula. Both positive log parts are finite because <i>v</i> is in the two Tomita domains. This proves the estimate. Now apply monotonicity to <i>C</i>, sum over the two choices of <i>D</i> and use modular inversion for the commutant.')
equation(r'D_C(v\Vert\Omega)\leq \pi q({\cal A},N_F)[v]+\log c_K.',16.5)
p('For an ensemble of trace-preserving preparations, average over messages, denoted by a bar. Convexity over unobserved branches, Donald’s identity against the vacuum and measurement monotonicity give, in bits,')
equation(r'I(X;Y)\ln 2\ \leq\ \pi\,\overline{\sum_i q({\cal A},N_F)[K_i\Omega]}'
         r'+\overline{\sum_i p_i\log c_{K_i}}.',16.2)
p('For any chosen Kraus representation this correction is bounded above by the mean Shannon entropy of its branch label, since each branch has norm at most one. A unitary has one branch with unit probability. The estimate does not apply to a free side channel supplying the message label.')
end([('Araki relative entropy',araki),('Joint receivers',pair(5)),('Null bound',prev(3)),('Localized information',longoxu)])


begin(7,'Application    /    When does the coefficient have physical meaning?','What the probes can certify',
      'Compare the cost of the original senders with a physical bound for localized unitary messages.')
heading('The two channels from the arithmetic window')
p('For the given arrow and complementary projection both branch norms are one. The last term of page 6 divided by ln 2 is the binary entropy of the source probability for an active sender. The earlier interval enclosures give these values, rounded up for the bound.')
table([('Active arm','State','Arrow','Probability','Correction bound'),
       ('Second','Trace','3/2','0.2964397998','0.876895301 bits'),
       ('Third','Arithmetic','9/4','0.1169199054','0.520441939 bits')],
      [96,98,65,108,U-367],right=[2,3,4],row=23)
p('For messages that leave the apparatus alone, the contribution is zero. Average over the messages. The receiver need never see the flag. Sharp branch operators may still have infinite energy. Smoothing by marked translations would require access to that motion.')
heading('Conditional passage to the physical radius')
p('Suppose a relativistic realization places the same probes in the causal diamond of a ball of radius <i>R</i> at rest. Identify <i>M</i> with the right wedge tangent at its left edge. Choose <i>W</i> as the right wedge tangent at the right edge. Locality gives the required commutation for <i>F</i> = <i>C</i>. With vacuum wedge modular flow given by the physical boosts, the separation is 2<i>R</i> at equal time.')
equation(r'K_M-K_W=\frac{4\pi R}{\hbar c}\,H_{\rm phys},\qquad'
         r'q({\cal A},N_C)[v]\leq\frac{2R}{\hbar c}\langle H_{\rm phys}\rangle_v.',16)
p('Here <i>K</i> is minus the logarithm of the vacuum modular operator. The difference holds on smooth Poincaré vectors, with the form bound extending as on page 5 by positive energy and the spectrum condition. For local unitary messages the branch correction vanishes. With mean physical excitation energy <i>E</i> this gives')
equation(r'I(X;Y)\ \leq\ \frac{2\pi R E}{\hbar c\,\ln 2}\quad\mathrm{bits}.',16.5)
note('A distinction for spacetime',
     'Bounding the history generator this way requires the same exterior to commute with the entire contracting history. This works along the chosen null ray. A boost expands the complementary coordinate, so the diamond assumption alone only proves the single-time bound. Neither assumption derives thermodynamic entropy or an area law.',True)
end([('Arithmetic weights',front(5)),('Smoothing',front(16)),('Wedge boosts',bw),('Bekenstein',bek),('Casini',casini)])


begin(8,'Worked probe    /    Read the same current at different scales','A calibration by probabilities',
      'Use the binary receiver and the two opposite signals of the common-origin study. Restrict to their single longitudinal current with the normalized transverse profile held fixed.')
p('The scalar current space uses measure <i>dp/p</i> on positive momentum, with forward generator given by multiplication by <i>p</i>. The detector, signal and dilated receiver smears are')
equation(r'f(u)=C(u-1)^2(2-u)^2\,{\bf 1}_{[1,2]}(u),\quad C=\sqrt{\frac{105}{2\pi}},'
         r'\quad\eta(u)=f(u+1/4),\quad f_r(u)=f(u/r).',14.9)
equation(r'\xi_f(p)=ip\int e^{ipu} f(u)\,du,\qquad'
         r'\sigma(f,g)=\mathrm{Im}\langle \xi_f,\xi_g\rangle=\pi\int f(u)g^\prime(u)\,du.',15.8)
p('Write <i>W</i>(<i>f</i>) for the Weyl unitary of the wave. In the convention with product phase exp(−<i>i</i>σ), measure the effect (1 + Im <i>W</i>(<i>f</i><sub>r</sub>))/2 on the preparations <i>W</i>(±η)Ω. The probability for the minus signal less that for the plus signal is')
equation(r'L(r)=e^{-m/2}\sin(2\sigma(f_r,\eta)),\qquad m=\|\xi_f\|^2=\frac{35}{48\pi}.',16)
top=y+12
xaxis=lambda r:M+36+(r-.30)*(U-55)/1.60
yaxis=lambda a:top+71-a*194
for a in [.3,0,-.3]:
    segment(xaxis(.30),yaxis(a),xaxis(1.90),yaxis(a),line if a else grey)
    text(M+27,yaxis(a)+3,'%g'%a,'Sans',8,grey,'right')
for r,s in [(.375,'3/8'),(.66,'0.66'),(1,'1'),(1.4,'1.4'),(1.75,'7/4')]:
    segment(xaxis(r),top,xaxis(r),top+143,orange if r in [.375,1.75] else line,.7)
    text(xaxis(r),top+156,s,'SB',8.6,orange if r in [.375,1.75] else grey,'center')
points=[(xaxis(float(q['scale'])),yaxis(float(q['signed_contrast']))) for q in read_table('scan')]
for a,b in zip(points,points[1:]):
    segment(*a,*b,teal,1.9)
c.setFillColor(HexColor(orange));c.circle(xaxis(1),H-yaxis(-.3035888665),3,fill=1,stroke=0)
text(xaxis(1)+11,yaxis(-.3035888665)+3,'−0.30359','SB',8.8,orange)
text(xaxis(1.65),top+31,'Signed contrast   L(r)','SB',8.4,teal,'right')
text(W/2,top+175,'Receiver scale   r = exp(s)','Sans',9.1,grey,'center')
y=top+190
p('At alignment the symplectic pairing is −45603/262144. The absolute probability difference is 0.3035888665. Zero contrast at an interior scale can mean cancellation, so the outer edges are the useful quantities.')
p('For the norm, twice <i>m</i> is the double integral of the squared divided difference of <i>f</i> on the real line by Parseval. On the unit square after translation the quotient is a polynomial. The two exterior tails add four times the integral of <i>f</i>(1 + <i>x</i>)²/<i>x</i> on (0,1). The calculation script also checks the equivalent logarithmic kernel.')
end([('Original receiver',origin(13)),('Shifted signals',origin(14)),('Weyl convention',em(8)),('Current waves',em(12))])


begin(9,'Resolution    /    The two tangencies','How accurately is the shift visible?',
      'The edges give a displacement relative to a probe dimension. Inverting those two numbers requires information about how the signal was prepared.')
p('Take a detector with support [<i>a</i>,<i>b</i>] and a signal that is a rigid copy to its left by δ, with 0 &lt; δ &lt; <i>a</i>. Contact occurs between [<i>ra</i>,<i>rb</i>] and [<i>a</i> − δ,<i>b</i> − δ]. Provided there is nonzero contrast arbitrarily close to both contacts from inside,')
equation(r'r_-=\frac{a-\delta}{b},\qquad r_+=\frac{b-\delta}{a},\qquad'
         r'\frac{b}{a}=\frac{1+r_+}{1+r_-},\qquad\frac{\delta}{a}=\frac{b}{a}-r_+.',16.5)
heading('Check visibility for the actual polynomial')
p('At first contact let <i>d</i> = 2<i>r</i> − 3/4. On the overlap, at distance <i>x</i> from the signal’s left edge, the leading product in the pairing is 2<i>C</i>²(<i>d</i> − <i>x</i>)²<i>x</i>/<i>r</i>². At last contact the sign reverses. Integration gives')
equation(r'\sigma(f_r,\eta)\sim\frac{35}{4r_-^2}(2r-3/4)^4\quad(r\downarrow3/8),\qquad'
         r'\sigma(f_r,\eta)\sim-\frac{35}{4r_+^2}(7/4-r)^4\quad(r\uparrow7/4).',14.7)
p('The hull of the nonzero scales therefore has endpoints 3/8 and 7/4. Insert the first and last crossings of a nonzero absolute threshold instead and the bias is of fourth-root order.')
rows=[('Threshold','First scale','Last scale','Inferred b/a','Inferred δ/a')]
for q in read_table('thresholds'):
    rows.append([q['threshold']]+['%.7f'%float(q[k]) for k in ('left','right','width_ratio','offset')])
rows.append(('Exact edges','0.3750000','1.7500000','2.0000000','0.2500000'))
table(rows,[95,95,95,108,U-393],row=21)
note('Interpretation',
     'These are deterministic thresholds applied to exact model probabilities. A confidence level would require a sampling model. Without the rigid-copy condition the same two numbers only give ratios of opposing endpoints, and even that reading can fail by cancellation.')
end([('Shifted pulse',origin(14)),('Localization comparison',origin(17)),('Contrast under rescaling',origin(18))])


begin(10,'Operator recovery    /    Keep products at different times','One binary effect recovers its wave',
      'Consider the detector by itself. The past algebra generated by its dilated effects contains all real Weyl amplitudes of all past waves. This step uses much more than the two contact scales.')
p('For wave vectors write <i>S</i><sub>x</sub> = Im <i>W</i>(<i>x</i>) and <i>C</i><sub>x</sub> = Re <i>W</i>(<i>x</i>). The binary effect determines the first operator. For θ equal to the imaginary part of the wave inner product, Weyl multiplication gives')
equation(r'2S_x S_y=e^{i\theta}C_{x-y}-e^{-i\theta}C_{x+y},\qquad'
         r'2C_x C_y=e^{i\theta}C_{x-y}+e^{-i\theta}C_{x+y}.',15)
p('The reversed products conjugate the coefficients. Each pair of equations can be inverted when sin(2θ) is nonzero. Fix any log scale <i>s</i> ≤ 0 and follow a sequence of past copies with a rational scale ratio.')
equation(r'x_j=\xi_{f_{\exp(s-jh)}},\qquad h=\log(17/16),\qquad'
         r'd_n=\sigma(f,f_{\exp(nh)}).',15.5)
heading('Recover the missing real part')
p('The first equation gives every cosine of a nearest difference. Combine the cosine of the difference from 0 to <i>n</i> − 1 with that from <i>n</i> − 1 to <i>n</i> in the second equation. The sum of the arguments gives the difference from 0 to <i>n</i>. Up to an overall sign the angles used are')
equation(r'd_1,\qquad d_{n-1}-d_n+d_1\quad(n\geq2),\qquad d_n=0\quad(n\geq12).',15.4)
p('The last equality is disjointness. Integrating the polynomials for the first thirteen tests gives rational angles strictly between 0 and 1/2. The smallest absolute sine is 0.04913579. All later steps repeat the last angle. The exact fractions are in chain.csv.')
p('As <i>n</i> tends to infinity, the waves converge weakly to zero by translation in log momentum. On exponential vectors the weak limit of their Weyl operators is exp(−<i>m</i>/2) times the identity. The recovered cosines therefore converge weakly to this same scalar times the missing cosine at 0. This puts the full unitary at every past scale in the algebra.')
heading('Recover arbitrary real amplitudes')
p('The wave curve is norm differentiable. Form a Weyl unitary of the difference between the waves at <i>s</i> + <i>t</i>/<i>n</i> and <i>s</i> using the known scalar phase. Its <i>n</i>th power tends strongly to the wave unitary of <i>t</i> times the derivative. At the endpoint use left differences and adjoints. Integrating by Riemann sums gives all real multiples of differences. Their closed real span contains each wave by weak convergence at the remote end of the past.')
end([('Weyl normalization',em(8)),('Current smear',em(12)),('Binary detector',origin(14))])


begin(11,'Localization    /    Work in logarithmic position','Which algebra lies beyond the probe?',
      'To recognize the recovered exterior, it suffices to prove density for real smears in an ordinary Sobolev norm. Here the current has a single real component.')
heading('The right half-line as a real space')
p('Put <i>g</i>(<i>x</i>) = <i>f</i>(exp <i>x</i>) for a real smooth smear supported compactly in the positive ray. Take unitary Fourier transforms, with a minus sign for log momentum and a plus sign for log position. The Mellin integral gives')
equation(r'\widehat{\xi_f}(k)=-\Gamma(1-ik)e^{\pi k/2}\widehat g(k),\qquad'
         r'\|\xi_f\|^2=\int_{\mathbb{R}}\pi k\mathrm{coth}\,(\pi k)\,|\widehat g(k)|^2\,dk.',15.6)
p('For the first equality damp momentum by exp(−ε<i>p</i>) and pass to the limit after integration. For the second, pair opposite frequencies using reality and the gamma reflection formula. The weight is comparable to (1 + <i>k</i>²)<super>1/2</super>. Thus completion gives real Sobolev space of order 1/2 on the whole log line.')
p('These waves generate <i>M</i>. Their Weyl algebra inside <i>M</i> is invariant under dilations and has cyclic vacuum by the earlier interval theorem. The vacuum expectation onto it therefore acts as the identity on vacuum vectors, and separation gives equality. The same argument after translation identifies the half-line at any <i>b</i> &gt; 0 with smears supported to its right.')
heading('The relative commutant at a finite endpoint')
p('Let <i>L</i> be the closed real space for smooth smears inside (0,<i>b</i>) and <i>K</i> that of the whole positive ray. In log position the symplectic form is')
equation(r'\sigma(g,h)=\pi\int_{\mathbb{R}}g(x)h^\prime(x)\,dx.',16.5)
p('Orthogonality to <i>L</i> means the distributional derivative vanishes below log <i>b</i>. The constant there is zero by square integrability. The remaining functions can be approximated from the right by a slight right shift, smooth convolution and truncation in the Sobolev norm. The same support approximation works from the left.')
equation(r'K\cap L^\prime=K_b,\qquad M\cap{\cal R}(L)^\prime={\cal R}(K_b)=M_b.',16.3)
p('Primes on real spaces denote symplectic complements. For the algebra equality take the commutant of the join of the Weyl algebras for <i>K</i>′ and <i>L</i>. The closed real sum is standard because it contains <i>K</i>′ and its symplectic complement contains <i>K</i><sub>b</sub>. The earlier Weyl commutant theorem applies directly.')
end([('Real-space duality',em(8)),('Half-line invariance',em(11)),('Interval cyclicity',em(12)),('Expectation',take)])


begin(12,'Density    /    Why this polynomial works','Where the pulse transform vanishes',
      'A gap in the span of past dilations could make the inferred exterior too large. For this polynomial the relevant transform has no zero in the closed right half-plane.')
p('Measure logarithmic distance from the far edge into the past by <i>t</i> = log(2/<i>u</i>). Set <i>c</i> = (log 2)/2 on this page. Negative dilations are now right shifts of the following function, extended by zero outside [0,2<i>c</i>].')
equation(r'h(t)=f(2e^{-t})=32C\,e^{-2t}(\cosh c-\cosh(t-c))^2.',16.3)
equation(r'H(z)=\int h(t)e^{-zt}dt=32C\,e^{-(z+2)c} I(c,z+2),\quad'
         r'I(c,w)=\int_{-c}^c(\cosh c-\cosh x)^2 e^{wx}dx.',14.5)
heading('Locate all possible zeros')
p('Regard the half-width <i>c</i> as variable. Differentiating the integral twice and integrating by parts twice in <i>x</i> gives the equation below. Boundary terms vanish because the kernel has a double zero. With <i>A</i> = cosh <i>c</i> − cosh <i>x</i>, its second derivative in <i>x</i> after squaring is 2 sinh² <i>c</i> − 6<i>A</i> cosh <i>c</i> + 4<i>A</i>².')
equation(r'I^{\prime\prime}-4\mathrm{coth}\, c\,I^\prime+(4-w^2)I=0,\qquad'
         r'Y=I/\sinh^2 c,\qquad -Y^{\prime\prime}+\frac{6Y}{\sinh^2 c}=-w^2 Y.',15.4)
p('As the half-width goes to zero, <i>Y</i> is asymptotic to a nonzero constant times <i>c</i>³, by scaling the integral to [−1,1]. A zero at any positive half-width would impose a second zero boundary value. Multiply the last equation by the complex conjugate of <i>Y</i> and integrate between the endpoints. The left side has strictly positive real energy. Thus −<i>w</i>² is real and positive.')
p('Every zero of <i>H</i> lies on Re <i>z</i> = −2. A numerical check gives positive imaginary parts 16.5702, 26.2049, 35.5286 and 44.7435. The proof is independent of the numerical search.')
heading('Control the inverse away from the zeros')
equation(r'z^3H(z)=8C-2C e^{-2cz}+O(|z|^{-1})\qquad(\mathrm{Re}\,z\geq-\gamma,\quad 0<\gamma<2).',15.8)
p('Integrate by parts using the two one-sided second derivatives and bound the remainder with one more integration. The first term dominates the second uniformly since exp(2<i>c</i>γ) &lt; 4. On the remaining compact part use absence of zeros. Thus 1/<i>H</i> has at most cubic growth in this entire half-plane.')
end([('Detector polynomial',origin(13)),('Current wave convention',em(12)),('Mellin placement',em(10))])


begin(13,'Exact result    /    Identify the algebra and its generator','The cut is at the far endpoint',
      'For this detector the entire interval follows from one effect and the origin flow. No second species or independent translation is used to generate it.')
heading('Reconstruct any compact test inside the interval')
p('Take any smooth real target φ compactly supported inside the positive <i>t</i> axis of page 12. Its Laplace transform Φ divided by <i>H</i> is analytic for Re <i>z</i> &gt; −2. On Re <i>z</i> ≥ −γ, repeated integration by parts on the target and the cubic bound give arbitrarily rapid decay at infinity. For large positive real part there is also exponential decay from the gap in the target’s support at zero.')
equation(r'\beta(t)=\frac{1}{2\pi}\int_{\mathbb{R}}e^{ikt}\frac{\Phi(ik)}{H(ik)}\,dk,\qquad'
         r'\varphi(t)=\int_0^\infty \beta(a)\,h(t-a)\,da.',16)
p('The inverse is real by conjugation. Moving the contour to the right gives zero for negative <i>t</i>. Moving it to −γ gives exponential decay on the positive axis. Fourier inversion proves the convolution. In the norm of order one, truncation at <i>T</i> and replacing the shifts by a mesh of width ε costs at most a target-dependent constant times exp(−γ<i>T</i>) + ε. Use the exact integrals of β in each cell and the two square-integrable derivatives of <i>h</i>.')
heading('Return to the observed algebra')
p('Pages 10 and 11 now give all smears inside (0,2) and no larger past. Allowing all dilations gives the entire positive half-line. The relative commutant and the translation formula on page 4 yield, with the generator on Fock space denoted by <i>P</i><sub>+</sub>,')
equation(r'{\cal P}={\cal R}(0,2),\qquad{\cal A}=M,\qquad N=M_2,\qquad Q=2P_+.',17.5)
p('Adding the very same shifted signal operators leaves this result intact. Each is already inside the interval and stays there under every contraction. The normalization is the far endpoint in the reference coordinate, distinct from the displacement 1/4 between the two smears.')
note('A finite estimate for one step',
     'In the weak limit on page 10 average the cosines from every twelfth copy and multiply by exp(<i>m</i>/2). On Ω the error is at most √((exp(<i>m</i>) − 1)/<i>n</i>) for <i>n</i> copies, or 0.03195 at 256. The distant smears are disjoint and nonnegative. Their real inner products are nonpositive by the divided-difference formula. Hence centered Weyl vectors have nonpositive cross terms. Factor out the anchor unitary and apply the bound for both signs. This controls one vector, with no estimate for synthesizing the ordered products.')
end([('Translation from two clocks',az),('Marked shifts',em(10)),('Earlier shifted detector',origin(14))])


begin(14,'Nonuniqueness    /    A test within the same outer interval','A localized change of phase',
      'Keep the arithmetic translation marked. Compare two assignments of the same apparatus to the reference current. Require identical ordered histories and even the same finite upper endpoint for localization.')
p('On one-particle space use the dilation group of page 2, with Fourier sign as on page 11. For λ &gt; 0 define a unitary using the following weighted integral over the past.')
equation(r'U_\lambda=-1+2\lambda\int_0^\infty e^{-\lambda t}V^{(1)}_{-t}\,dt,\qquad'
         r'U_\lambda(k)=\frac{\lambda-ik}{\lambda+ik}.',16.6)
p('Its multiplier has modulus one. Both it and its inverse preserve the real positive-ray space since dilations in either direction do. Its Fock lift <i>D</i> preserves <i>M</i>, Ω and the origin clock. Apply the same change on each active site to commute with site matrices. The conjugated apparatus has the same internal state, multiplication and all vacuum correlations at all modular times.')
heading('Even an upper localization guarantee survives')
p('For a smear supported in (0,<i>b</i>) the operation reads')
equation(r'\widetilde f(u)=-f(u)+2\lambda u^\lambda\int_u^b v^{-\lambda-1}f(v)\,dv'
         r'\qquad(0<u<b).',16.5)
p('It vanishes beyond <i>b</i>. This follows for the entire interval space by closedness and the past integral. Yet the image obeys an extra real linear constraint, by exchanging the integrals,')
equation(r'\int_0^b u^{\lambda-1}\widetilde f(u)\,du=0.',16)
p('The functional is continuous by Cauchy–Schwarz in log position and is nonzero on positive test smears. Thus the interval image is proper. For the transformed binary experiment the observed algebra stays <i>M</i>. Page 11 gives')
equation(r'\widetilde N=D M_2 D^*\supseteq M_2,\qquad \widetilde Q=2D P_+ D^*.',16.7)
p('In fact this cannot be any marked half-line. If it were at <i>b</i> &gt; 0, comparing both modular groups would give <i>D P</i><sub>+</sub><i>D</i>* = (<i>b</i>/2)<i>P</i><sub>+</sub>. Remove this scale by a dilation. The remaining one-particle unitary would commute with multiplication by momentum and all dilations, hence be constant by simple spectrum and translation invariance in log momentum. The displayed phase is no constant times a dilation phase.')
end([('Earlier phase test',origin(13)),('Marked motion',em(10)),('Common site origin',origin(9)),('Current intervals',em(12))])


begin(15,'Comparison    /    Same data and different energies','How large is the remaining freedom?',
      'Each new realization reproduces the entire scale scan, even its apparent displacement of 1/4. The energy assigned by the marked translation is unbounded across these realizations.')
p('Use the coherent wave of the receiver as an energy test, with support up to 2. Denote the measured mean in the transformed wave by angle brackets. Parseval gives the marked energy and the first moment of its density. Commutation with the origin clock leaves the latter invariant.')
equation(r'E_\lambda=\pi\int_0^2 |\widetilde f^\prime|^2\,du,\qquad'
         r'\pi\int_0^2 u|\widetilde f^\prime|^2\,du=\frac{3}{2},\qquad'
         r'\langle\widetilde Q\rangle=2.',16)
p('The original marked mean is one. On (0,1) the new smear is exactly a positive coefficient times <i>u</i><super>λ</super>. For λ &gt; 1/2 this gives the lower bound')
equation(r'A_\lambda=2\lambda\int_1^2 v^{-\lambda-1}f(v)\,dv,\qquad'
         r'E_\lambda\ \geq\ \frac{\pi\lambda^2 A_\lambda^2}{2\lambda-1}.',16.4)
p('The numerator tends to a positive limit. Energy on [1,2] remains bounded at the limiting parameter. The same divergence occurs for either shifted signal, since the positive smear starts at 3/4.')
rows=[('Phase λ','Origin moment','Marked energy','Marked product','History product')]
for q in read_table('filter'):
    rows.append([q['lambda']]+['%.5f'%float(q[k]) for k in ('boost_moment','marked_energy','marked_product','history_product')])
table(rows,[73,106,107,107,U-393],row=19.4)
p('The checks integrate the tail exactly and compare pairings at five scales per parameter. The marked product uses the common upper endpoint 2.')
note('Direction of the inequality',
     'The exterior bounds the history cost from above as on page 5. There is no uniform reverse bound. The ambiguity is in placing abstract probes relative to a fixed mark. Given their actual operators and the mark together, both costs are defined.',True)
end([('Physical comparison',origin(17)),('Normalization',origin(14)),('Paired clocks',pair(4))])


begin(16,'Rigidity    /    A sufficient check on physical preparation','When a second pulse fixes the phase',
      'Suppose the two actual scalar waves are known to be rigidly displaced copies in physical position. Their displacement can be unknown. This premise alone removes every residual phase except sign and scale.')
p('Take the detector and shifted pulse of page 8. Allow any common one-particle unitary that preserves the real half-line and commutes with its dilations. Assume the resulting real smears <i>f</i>* and η* have bounded upper support, and on the full line after extension by zero satisfy')
equation(r'\eta_*(u)=f_*(u+\delta_*),\quad\delta_*>0,\qquad'
         r'\eta(u)=f(u+\delta),\quad\delta=1/4.',16.3)
p('The full-line identity rules out clipping at the origin. The scalar dilation spectrum is simple. By page 11 the two log Fourier transforms acquire the same phase. Write <i>F</i> and <i>G</i> for the integrals of <i>f</i> and η against <i>u</i><super>z−1</super>, and star subscripts for the new smears. The common multiplier cancels, so')
equation(r'F_*(z)G(z)=G_*(z)F(z)\qquad(\mathrm{Re}\,z>0).',16)
p('Indeed on the imaginary axis this is equality of Fourier transforms of log convolutions. The original log smears have compact support. The new ones are square integrable in log position with bounded upper support, so the convolution identity can be integrated against any positive exponential in log position.')
heading('Integer moments determine the shape')
p('Set <i>m</i><sub>n</sub> = <i>F</i>(<i>n</i> + 1), <i>g</i><sub>n</sub> = <i>G</i>(<i>n</i> + 1) and let <i>r</i><sub>n</sub> be the ratio of the new moment to the original one, common to both pulses. Expand the translated moment by the binomial theorem.')
equation(r'r_n(g_n-m_n)=\sum_{j=0}^{n-1}\binom{n}{j}(-\delta_*)^{n-j}r_jm_j\qquad(n\geq1).',16)
p('Since the positive original smear moved to the left, the coefficient on the left is strictly negative. Induction using the original binomial expansion gives <i>r</i><sub>n</sub> = <i>r</i><sub>0</sub> <i>a</i><super>n</super> for <i>a</i> = δ*/δ. Polynomials are dense on the common compact interval, so <i>f</i>* equals (<i>r</i><sub>0</sub>/<i>a</i>)<i>f</i>(<i>u</i>/<i>a</i>). Norm preservation fixes the factor to ±1. The original log transform is nonzero almost everywhere by analyticity, so the entire unitary is a sign times a dilation.')
note('What can be checked internally?',
     'Translation by 1/8 of the recovered step takes the shifted pulse back to the detector in both realizations. That equality tests the recovered motion. Identifying the two pulses as literal copies under independent physical transport is stronger. One known physical length then fixes the scale.')
end([('Physical displacement',origin(14)),('Origin clock ambiguity',origin(13)),('Arithmetic scale',em(10))])


begin(17,'Stability    /    Exact localization at finite precision','A weak late pulse can move the cut',
      'Keep the binary receiver fixed. Change only the two opposite source displacements by adding a small, distant copy of the detector smear. Every member of this family has bounded support.')
equation(r'\eta_\epsilon=\eta+\epsilon f_d,\qquad f_d(u)=f(u/d),\qquad d\geq4,\quad\epsilon>0.',16.6)
p('On the original response range the added smear is disjoint from the receiver, so both probabilities stay exactly the same. The extra response can occur only between scales <i>d</i>/2 and 2<i>d</i>. Cauchy–Schwarz and the Weyl formula give')
equation(r'\sup_{r>0}|L_\epsilon(r)-L(r)|\leq2m e^{-m/2}\epsilon,\qquad'
         r'E_+(\eta_\epsilon)=1+\epsilon^2/d.',16.4)
p('The energy uses disjoint derivative supports. The added one-particle norm is ε√<i>m</i>. Products of any fixed number of dilated signal unitaries and receiver effects have vacuum expectations converging uniformly in all the scales as ε goes to zero. Expand the effects into Weyl terms. Each pairing changes by order ε, uniformly by unitarity of dilation.')
heading('The exact algebra still detects the extra copy')
p('By page 13 the receiver already generates the unperturbed signal in the past. Multiply it out of the new signal at every past scale. This leaves unitaries with argument ε times the dilated distant wave. The derivative argument on page 10 recovers every real multiple for each ε &gt; 0. The density theorem rescaled by <i>d</i> now gives precisely the interval (0,2<i>d</i>). The new generator is 2<i>dP</i><sub>+</sub>.')
rows=[('Scale d','Cut','Marked energy','History product','Scan error at most')]
for q in read_table('echo'):
    rows.append([q['d'],q['cut'],'%.10f'%float(q['marked_energy']),'%.6f'%float(q['history_product']),
                 '%.8f'%(float(q['late_bound'])+.0000000051)])
table(rows,[70,59,120,112,U-361],row=21)
p('The table uses ε = 1/<i>d</i>. At fixed <i>d</i> the cut already jumps as ε leaves zero. With increasing <i>d</i>, vanishing measurement errors and converging marked energy coexist with an unbounded change in the cost of the exact cut.')
note('Stable information for a fixed binary receiver',
     'For small ε set τ = ε√<i>m</i> ≤ 1/2. The coherent-state trace distance is √(1 − exp(−τ²)) ≤ τ for either sign. The output entropy and its average conditional entropy each change by at most the binary entropy of τ. Thus discarding this extra pulse costs at most twice that entropy in received bits even when the exact cut jumps.')
end([('Physical signals',origin(14)),('Energy and support',origin(17)),('Earlier approximation',origin(18))])


begin(18,'Conclusion    /    What would establish a physical second clock?','What the arithmetic preparation fixes',
      'The same probes supply a modular separation once their local placement is fixed.')
table([('Available input','Conclusion','Page'),
       ('Recurrent arithmetic corner alone','No nontrivial continuous half-sided motion','2'),
       ('Placed exchange and full dilation history','Proper cut on the observed space','3–4'),
       ('Exterior commuting with the probes','Upper bound on the modular cost','5–7'),
       ('Binary polynomial detector in the current','Twice the marked generator','8–13'),
       ('History law and a common outer endpoint','Phase ambiguity remains','14–15'),
       ('Independent rigid displacement','Scalar rigidity up to sign and scale','16'),
       ('Approximate histories without tail control','No uniform estimate of the exact cut','17')],
       [218,236,U-454],right=[2],row=22)
heading('A direct comparison using the same physical probes')
p('Given an independently realized candidate wedge <i>W</i>, the test is agreement of its vacuum flow with the recovered flow on the observed space. First check that the candidate group preserves that space. Then it suffices to compare matrix elements on finite words <i>X</i>, <i>Y</i> in the probes and their dilations at a dense set of clock times.')
equation(r'\langle X\Omega,\Delta_{W}^{it}Y\Omega\rangle'
         r'=\langle X\Omega,\Delta_N^{it}Y\Omega\rangle.',16.7)
p('Density and continuity imply equality of the two clocks there. With a common origin this identifies the translations in units of the separation. On a single scalar component the rigid-copy test is a sufficient alternative within the class on page 16. Neither test needs access to unobserved species. Neither proves that those species share the same calibration.')
heading('What remains open for the physical bound')
p('The placed exchange gives a cut. Its ability to implement the polynomial detector, certify a rigid displacement or synthesize the weak limits at controlled tensor height remains open. Thermodynamic black-hole entropy would require further physical input.')
note('Next test',
     'Can a second arithmetic matter system certify that a pulse has moved rigidly, independently of the inferred translation? Can exterior relative entropy bound the error of discarding weak tails for the original three-arm exchange?')
end([('Original exchange',front(5)),('Continuous sector',em(10)),('Exterior penalties',origin(10)),('Physical bound',bek),('Entropy',casini)])

c.save()
with fitz.open(tmp/'body.pdf') as pdf:
    for pg,rect,data in formulas:
        with fitz.open(stream=data,filetype='pdf') as src:
            pdf[pg].show_pdf_page(rect,src,0)
    pdf.save('second-cut.pdf',garbage=4,deflate=True,use_objstms=1)
with fitz.open('second-cut.pdf') as pdf:
    for pg in pdf:
        assert len(pg.get_links())>=3 and '\ufffd' not in pg.get_text()
        assert all(ch[1] for span in pg.get_texttrace() for ch in span['chars']),pg.number+1
scratch.cleanup()
