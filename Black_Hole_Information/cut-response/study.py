from pathlib import Path
import csv, tempfile
scratch=tempfile.TemporaryDirectory(prefix='atg-cut-response-')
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
c.setTitle("Which cut moves a record?")
c.setAuthor("Adelic ATG · black hole information")
c.setSubject('Position measurements, reconstructed translations and direction of a record')
M=48; R=W-M; U=R-M
ink='#142D42'; teal='#096B63'; orange='#97411F'; grey='#435E70';line='#C9DAD9';pale='#EDF6F4';faint='#F5F7F9';light='#F9EFE8'
formulas=[]
revision='36e3c850ae115c3a75598f16c743c3e0a4d20e95'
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
    text(R,36,'CUT RESPONSE    /   %02d  OF  21'%i,'SB',8.1,grey,'right')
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
    text(M,807,'Adelic ATG   /   Which cut moves a record?','Sans',8.1,grey)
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


rec=lambda pg:note_link('record-region',pg)

write=lambda pg:note_link('null-writes',pg)

begin(1,'Result   /   Identifying a direction from measurements','Which cut moves a record?','Given two independently reconstructed families of modular cuts, can the arithmetic positions determine which null direction each record occupies, with a signal that survives refinement?')
note('The answer depends on what constitutes the record','The cut responses identify the directions used by a measured position projection. If that projection occupies just one line, a repeat of the original half-window test gives a large, uniform gap. The data alone leave the location of the individual coherent shifts undetermined.')
p('A position bit can be measured twice with one cut displacement between the readings. In the product current model, a shift of two interval widths gives the following bounds for a bit confined to one line. The instruments here are ideal projective measurements.')
table([('Original test on each arm','Along its line','Along the other line'),
       ('Arms 1 and 3, arithmetic state','Above 36.9%','Zero'),
       ('Arm 2, normalized trace','Above 25.6%','Zero')],[218,126,U-344],right=[1,2],row=25)
heading('The same matter interaction reaches both lines conditionally')
p('Interpose a measurement of one position evolved by the interacting modular clock. At duration eight the probability that the first bit flips exceeds 5 × 10<super>−6</super> for every choice of the two arms. If the measured bits occupy both directions, this one reader must reach both. No placement of the complete records is needed for this implication.')
heading('Two independent failures of uniqueness')
p('A conserved arithmetic sign changes the location of a single transition while preserving every position, every joint interaction and both cut families. Separately, an arbitrarily rare real position cell can generate a proper second cut with an arbitrarily weak response on all original position projections.')
note('Guide','Pages 2–8 derive the direction test. Pages 9–12 give the arithmetic pulse and the flip experiment. Pages 13–17 treat hidden transitions and weak cuts. Pages 18–21 distinguish the resolution limits, present the checks and state what remains open.')
end([('Previous problem',write(21)),('Cut reconstruction',cut(4)),('Complementary clocks',paired(4)),('Position event',front(5))])


begin(2,'Observations   /   What it means to compare two cuts','Two clocks must act on the same probes','The physical input is access to displacements computed from modular comparisons on the original measurements. Two unrelated Hilbert spaces would give no such comparison.')
p('Let Ω denote the common reference vector. For a half-line with origin dilation V(s) and a second cut at d, the vacuum modular groups of the two algebras give the translation identity below, in the orientation with length multiplier exp(s).')
equation(r'V(s)=\Delta_0^{-is/(2\pi)},\qquad V(s)\Delta_d^{is/(2\pi)}=T((e^s-1)d).',16.5)
p('For a marked affine family this follows by conjugating V by the translation to d. A standard half-sided modular inclusion gives the intrinsic group in units set by its first step. The sign for a left ray is reversed. Compositions and inverses give arbitrary displacements.')
heading('What we grant for the identification test')
p('Use two named, strongly commuting groups T<sub>u</sub>, T<sub>v</sub> with positive generators, fixing Ω. Use the orientation u = T + X, v = T − X. Under the common boost their parameters scale by opposite factors. Allow each translation to act on the same measured projections. No calibration of the relative length units is needed to decide whether a response is zero.')
equation(r'V(s)T_u(a)T_v(c)V(s)^*=T_u(e^s a)T_v(e^{-s}c).',16.5)
p('Granting this comparison is stronger than knowing two separately reconstructed spectra. The arithmetic state on the finite factor is recurrent. The continuous current representation, its vacuum and the placement of arithmetic operations enter separately.')
heading('Where a line assignment has a precise meaning')
p('Most results use the product net below, with independent marked current channels on each line, a product vacuum, locality on each line and a unique translation-invariant vector per line. The vacuum separates bounded local algebras.')
equation(r'\mathcal{D}(I,J)=\mathcal{A}_u(I)\,\overline{\otimes}\,\mathcal{B}_v(J).',17)
p('An operator is purely on u if it belongs to the first factor, and conversely for v. A mixed operator can use both. The labels are meaningful relative to the two cut families. Exchanging all names together changes no physics.')
end([('Affine identity',front(11)),('Observed space',cut(3)),('Product currents',em(17)),('Clock freedom',paired(3))])


begin(3,'Arithmetic data   /   An event already present at finite height','Use the original doubling test','A single coarse question about position has a probability bounded away from zero and one. This avoids relying on a sequence of cells whose probabilities tend to zero.')
p('Let L<sub>m</sub> be the least common multiple of the integers up to m. On the arithmetic window use normalized finite-coordinate Haar measure dy. The trace τ and the arithmetic state ψ both read the identity coefficient first.')
equation(r'0<x\leq 1,\quad y\in L_{\lfloor 1/x\rfloor}\widehat{\mathbb{Z}},\qquad d\tau=\frac{dx\,dy}{V},\qquad d\psi=\frac{dx\,dy}{Zx}.',16.3)
p('Write w<sub>q</sub> for simultaneous multiplication by a positive rational q, restricted to starts and ends in the window. Let P<sub>q</sub> = w<sub>q</sub>*w<sub>q</sub>. The doubling test is exactly')
equation(r'B=P_2=\mathbf{1}_{\{x\leq 1/2\}}.',19)
p('The real endpoint requires x ≤ 1/2. Conversely doubling preserves integrality and moves into a shell with no stronger divisibility requirements. The complement is the entire first shell. Denote the copy of B on arm j by B<sub>j</sub>. The vacuum restriction is ψ tensor τ tensor ψ in the placement under study.')
table([('Law','Probability p of yes','Approximation','Variance p(1 − p)'),
       ('Arithmetic ψ','1 − log(2)/Z','0.28436351','0.20350090'),
       ('Trace τ','1 − 1/(2V)','0.16999897','0.14109932')],[115,134,114,U-363],row=24)
p('Using this real event on the third arm assumes the original position measurements of the question. The third factor of the bare joint interaction uses square labels. A source test for its q = 2 term alone would test a different threshold there.')
heading('Which measurements are given?')
p('A one-time position histogram in the vacuum cannot distinguish any translations, since the vacuum is invariant. The first experiment uses two ordered readings with the ordinary Lüders state update. An ordered two-point function also suffices. More general reset instruments with the same single-time effects need not give this statistic.')
note('Refining a measurement','Keep the binary test available as a coarse operation. Measuring every fine cell and then forgetting its name can dephase additional coherences. Page 18 separates these procedures.',True)
end([('Window',window(3)),('Original receiver',front(5)),('Real reconstruction',detect(13)),('Embedding',detect(20))])


begin(4,'Identification theorem   /   One displacement on each axis','An exact test for an unused direction','For a local projection B, first measure B in the vacuum, then measure its translate along one named line. Count the runs in which the outcomes differ.')
equation(r'B_j(a)=T_j(a)B T_j(a)^*,\qquad j\in\{u,v\}.',16)
p('Here the subscript denotes a direction. Write ω for the vacuum. Summing the two mismatch branches gives an exact identity even when the measurements fail to commute.')
equation(r'D_j(a)=\omega\left(B(1-B_j(a))B+(1-B)B_j(a)(1-B)\right)')
equation(r'=\omega((B-B_j(a))^2)=\Vert (T_j(a)-1)B\Omega\Vert^2=2p-2\,{\rm Re}\,\omega(BB_j(a)).',15.2)
note('Theorem in the product current net','For every nonzero displacement a, D<sub>v</sub>(a) vanishes exactly when B is purely on u. Exchange u and v for the converse test. A nonconstant projection with two nonzero answers is mixed.')
heading('Why a single exact zero suffices')
p('Zero mismatch means the translated vector agrees with the initial one. The spectral measure of BΩ would have to be supported on the multiples of 2π/|a|. There is no positive eigenvalue. Dilation would generate an uncountable orthogonal set of eigenvectors in a separable space. Hence the vector lies in the kernel of the v generator.')
p('That kernel consists of all u vectors tensored with the v vacuum. Projecting BΩ onto it is the same as acting on Ω with the vacuum slice E<sub>u</sub>(B) on u, with identity on v. Both operators are in a common local rectangle. Separation implies B = E<sub>u</sub>(B). The reverse implication is immediate.')
heading('What one bit tells us')
p('A pure nonconstant bit determines the direction of its record if the whole record is already known to be on one line. Otherwise it determines its own direction. Apply the zero test to all generators of a measured position algebra to locate that algebra. A fixed zero direction passes to products and strong closure.')
p('An exact zero is a mathematical condition. A finite experiment needs a gap for the alternatives under consideration. The next page derives one without knowing the shape of the projection.')
end([('Current support',em(12)),('Independent currents',em(17)),('Translation spectrum',rec(15))])


begin(5,'Quantitative theorem   /   A projection confined to one line','A finite shift with a uniform gap','Suppose B is purely on one line and localized in an interval of length at most ℓ in that line’s cut units. Translate it along that line by a distance a greater than ℓ.')
equation(r'D(a)\geq 2p(1-p)\left[1-\frac{1}{\pi}\log\frac{a^2}{a^2-\ell^2}\right].',19)
p('The bound is useful once the bracket is positive. It uses only locality, positive energy and absence of an invariant component after centering. An independent width bound is needed to specify a finite shift. Page 17 gives an intrinsic instance of such a bound.')
heading('Proof from the translation spectrum')
p('Let μ be the positive spectral measure of (B − p)Ω. Its mass is v = p(1 − p) and there is no atom at zero. Let S(t) be the imaginary part of the corresponding correlation. It equals the sine transform of μ. Local commutation implies S(t) = 0 for |t| ≥ ℓ, and |S(t)| ≤ v.')
equation(r'S(t)=\int_0^\infty \sin(tp)\,d\mu(p),\qquad \frac{d\mu}{dp}=\frac{2}{\pi}\int_0^\ell S(t)\sin(tp)\,dt\quad(p>0).',15.5)
p('The second statement follows by Fourier inversion of the odd extension of μ, whose transform has compact support. The spectral variable in the integral is momentum. Insert a factor exp(−εp) in the cosine transform and let ε decrease to zero. Since a &gt; ℓ the denominators stay away from zero.')
equation(r'\int_0^\infty\cos(ap)\,d\mu(p)=-\frac{2}{\pi}\int_0^\ell\frac{t S(t)}{a^2-t^2}\,dt.',17.2)
p('Taking absolute values gives the logarithmic error in the theorem. The mismatch is twice the mass minus twice this real correlation.')
table([('Displacement','Relative error cap','ψ mismatch above','τ mismatch above'),
       ('2 widths','0.09158','0.3697','0.2563'),
       ('4 widths','0.02055','0.3986','0.2763'),
       ('8 widths','0.00502','0.4049','0.2807')],[108,120,136,U-364],row=22)
p('These are lower bounds on probabilities, independent of the number of rational exchange labels. The orthogonal line gives zero for all displacements.')
end([('Spectral inversion',rec(15)),('Current locality',em(12)),('Cut units',front(11))])


begin(6,'Mixed observables   /   What the responses determine','Separate the two directional weights','A projection may act on both line factors. Measuring two directional responses recovers three squared norms because their sum is known from the one-time probability.')
p('Decompose the centered vector (B − p)Ω into its parts exciting only u, only v, and both. Denote their squared norms by x, y and z. For a direction j let d<sub>j</sub> be half the mean mismatch under uniform translations from zero to A, in the limit of large A.')
equation(r'd_j=\lim_{A\to\infty}\frac{1}{2A}\int_0^A D_j(a)\,da=\Vert(1-\mathbf{1}_{\{0\}}(P_j))B\Omega\Vert^2.',16.2)
p('This is the mean ergodic theorem. It requires no decay rate. Set v<sub>B</sub> = p(1 − p). From d<sub>u</sub> = x + z, d<sub>v</sub> = y + z and x + y + z = v<sub>B</sub> one obtains')
equation(r'x=v_B-d_v,\qquad y=v_B-d_u,\qquad z=d_u+d_v-v_B.',17.2)
p('In particular d<sub>v</sub> is the squared vacuum-vector distance to the u slice. Small values have a state-dependent meaning. They need not control operator norm or the behavior on a rare prepared input.')
heading('A finite test without assuming purity')
p('Let the widths be bounded by L<sub>u</sub> and L<sub>v</sub>. Translate along the diagonal with positive generator L<sub>u</sub>P<sub>u</sub> + L<sub>v</sub>P<sub>v</sub>. The only joint invariant vector is the vacuum. For parameters above one both interval projections are disjoint. The product net then gives commutation even for this timelike comparison.')
equation(r'\sqrt{D_u(2L_u)}+\sqrt{D_v(2L_v)}\geq \Vert(T_u(2L_u)T_v(2L_v)-1)B\Omega\Vert.')
p('The triangle inequality gives this relation. Applying page 5 to the right side shows that at least one axial mismatch is at least one fourth of the corresponding pure bound. For the half-window event it exceeds 0.064 on every arm.')
note('A useful check on the model','Commutation for disjoint projections on both lines is stronger than ordinary spacelike locality. The diagonal argument uses the product net. It does not apply automatically to a field carrying reciprocal momenta.',True)
end([('Product net',em(17)),('One-field alternative',paired(3)),('Two-line test',write(10))])


begin(7,'Finite resolution   /   A quantitative estimate with a spectator','How far must a mixed probe move?','For m independent current channels on the translated line there is an explicit finite-distance error estimate. The untouched line may contain arbitrarily many additional degrees of freedom.')
p('Use interval width one by scaling. At distance d &gt; 1 define the quantities below. For z &lt; 1 the error in estimating d<sub>u</sub> on page 6 by one half-mismatch is bounded as follows, with e the base of the natural logarithm.')
equation(r'\rho=\frac{4m}{\pi^2(d-1)^2},\qquad z=e^2\rho,\qquad \left|\frac{D_u(d)}{2}-d_u\right|\leq\rho+\frac{z^2}{1-z}.',17.2)
heading('Separate the covariance of disjoint current intervals')
p('Use waves ξ<sub>f</sub>(p) = ip times the Fourier transform of a real smear on [−1/2,1/2], in measure dp/p. The unshifted test against a translate of ξ<sub>g</sub> has real inner product')
equation(r'-\int\!\!\int\frac{f(x)g(y)}{(d+y-x)^2}\,dx\,dy.',17.5)
p('Damp the Fourier integral by exp(−εp) and pass to the limit at separated supports. Expand in (x−y)/d. For unit waves, moments of degree k are bounded by (2/π)2<super>−k</super> by the Fourier estimate of the previous study. Thus order n costs at most 4(n+1)/(π²d<super>n+2</super>) per channel after the binomial sum. Summation gives ρ.')
heading('Keep the other line inside the estimate')
p('Expand B first in finite Weyl sums with bounded coefficients on the other line. The vacuum product differs from the product of the two partial vacuum slices by the nonconstant terms in the exponential of minus this inner product. Each separated order n term costs at most ρ<super>n</super>(ne)<super>n</super>/n! for a contraction. Order one has the sharper cost ρ.')
p('Indeed the moment estimates proved in the previous study hold for operator coefficients by taking arbitrary unit-vector matrix elements before applying the scalar inequality. Products of these moments stay bounded on the entire spectator. Use n! ≥ (n/e)<super>n</super> and sum from order two. Bounded strong approximation extends the result to the local algebra. The constant term is ‖E<sub>v</sub>(B)Ω‖².')
p('For three translated currents, sixteen widths give absolute error below 0.0071. This estimate deteriorates if the channel count grows at fixed distance.')
end([('Fourier estimate',write(15)),('Moment proof',write(16)),('Vacuum products',em(7)),('Smears',em(12))])


begin(8,'Experimental precision   /   A rule and its limits','A finite decision when a bit is pure','Consider the three original position events. Suppose each is known to occupy just one direction. The ideal model permits a simple finite experiment even before any matter pulse.')
p('For every arm use independent runs on the two axes. Compare at twice the respective width bounds. On the inactive axis the mismatch probability is zero. On the active axis use 0.256 as a conservative lower bound. One mismatch identifies that direction under the stated hypothesis.')
bar(M,y,U,111,faint)
for i,(lbl,a,b0) in enumerate([('Arms 1 and 3',.369,teal),('Arm 2',.256,teal),('Inactive axis',0,grey)]):
    yp=y+21+33*i
    text(M+12,yp,lbl,'Sans',9.7,ink)
    segment(M+131,yp-3,R-78,yp-3,line,.6)
    bar(M+131,yp-8,(U-209)*a/.4,10,b0)
    text(R-11,yp,'> %.1f%%'%(100*a) if a else '0%','SB',9.7,b0,'right')
y+=123
p('At fourteen trials per arm per axis, the probability of missing any active direction is bounded by 3 × (1 − 0.256)<super>14</super> &lt; 0.05. There are six settings and 84 trials. A mismatch on both axes contradicts purity in the ideal model.')
heading('Allow bounded errors on both axes')
p('Suppose systematic errors change each mismatch probability by at most 0.01. Use a threshold of 0.128. Each wrong classification then requires a one-sided sampling error of at least 0.118. With independent identically prepared trials the probability of any error among the six decisions is at most')
equation(r'6\exp(-2n\cdot 0.118^2)<0.05\qquad (n=172).',17.5)
note('The promise matters','A small nonzero response cannot be distinguished uniformly from zero by finite sampling without some lower bound. The decision rule separates the two pure alternatives. It cannot certify purity against arbitrary mixed competitors.',True)
p('If the cut comparison does not give a width bound, exact zeros still have the meaning on page 4. A distance-doubling search can find a strong active response on a pure interval, with no universal stopping distance in uncalibrated units.')
end([('Resolution caveat',cut(17)),('Earlier trial counts',write(8)),('Calibration issue',front(13))])


begin(9,'The matter pulse   /   A signed law for all rational paths','One exchange moves all three bits','Return to the original three-arm interaction and the vacuum restriction ρ = ψ tensor τ tensor ψ. Here t is an internal duration. The state is evolved from ρ under the interacting clock.')
equation(r'h_q=\tau(P_q),\quad J_q=w_q\otimes w_q\otimes w_{1/q^2},\quad G=\sum_{q>1} h_q^2 h_{q^2}(J_q+J_q^*).')
equation(r'R=-\log x,\quad K=R_1+R_3+G,\quad U_t=e^{-itK},\quad X_i(t)=U_t^* B_i U_t.',15.8)
p('Use the previous unit coupling. The reference ρ is stationary for the free part. The state with density proportional to exp(K) would be stationary for K itself and would give no change in a one-time probability. The initial product state matters here.')
heading('Exact sign by pairing source and target')
p('Write z for the three starting positions and qz for their joint image by the multipliers q, q and 1/q². Let f<sub>q</sub>(t,z) be the coefficient of U<sub>t</sub> from z to qz. Integrate over the admissible sources for each q. Then')
equation(r'\rho(X_i(t)-B_i)=\sum_{q>1}\int (1-q)\, |f_q(t,z)|^2\, [B_i(qz)-B_i(z)]\,d\rho(z).',15.6)
p('Indeed successive arrows multiply their labels and the free phases are diagonal. The interaction-picture expansion is absolutely summable in norm. Distinct joint labels are orthogonal under the diagonal expectation. Unitarity gives a probability distribution on the outputs for almost every input.')
p('The compressed arrows have real unit matrix elements and K has a real diagonal. Transposition, the linear anti-automorphism interchanging each arrow with its adjoint and fixing diagonal functions, therefore fixes U<sub>t</sub>. Reverse transitions have equal amplitude. This also follows by reversing paths and their dwell times in the series. The product trace is invariant under each partial change of variables. The ρ density gains a factor q.')
note('No cancellation between endpoints','For q &gt; 1 the first two x coordinates increase and the third decreases. The half-window probability therefore increases weakly on arms one and two and decreases weakly on three. Interference within a single endpoint is still possible. Page 10 controls it.')
end([('Same generator',write(2)),('Exchange weights',front(7)),('Position response',detect(10))])


begin(10,'Uniform lower bounds   /   Interference at a single endpoint','Keep one label and control all the others','Assign l(q) = l(1/q) = h<sub>q</sub>² h<sub>q²</sub> for q &gt; 1 and l(1) = 0. Put b = 3/2, λ = l(b), β = log b. The earlier rational enclosures are checked again here.')
equation(r'\sum l<M=.027,\quad \sum l^2<S=7.27\,10^{-5},\quad \sum_q l(q)l(b/q)<L=2.7\,10^{-6}.',14.8)
p('For 0 &lt; t ≤ 8 define the rate below. The first insertion has phase integral of magnitude t sinc(βt/2), with sinc z = sin(z)/z. Two insertions cost at most Lt²/2 for the specified endpoint. For n ≥ 3 use the convolution bound S M<super>n−2</super> by Cauchy–Schwarz and the simplex volume t<super>n</super>/n!. Sum using the largest successive ratio in the tail.')
equation(r'|f_b(t,z)|\geq t\,A(t),\qquad A(t)=\lambda\,{\rm sinc}(\beta t/2)-\frac{Lt}{2}-\frac{SMt^2}{6(1-Mt/4)}.',15.8)
p('The bound is pointwise on the b source. Define μ<sub>q</sub> = ψ(P<sub>q</sub>) and k<sub>q</sub> = ψ(P<sub>q</sub> with x ≤ 1/2 &lt; qx). Let s and c list the three source masses and the parts crossing the threshold.')
equation(r's=(\mu_b,h_b,\mu_{b^2}/b^2),\qquad c=(k_b,1/(12V),k_{b^2}/b^2).',16)
p('On arm two the crossing strip is 1/3 &lt; x ≤ 1/2 with even finite coordinate. On arm three use the forward b² change of variables in reverse. For a set I of tested arms define m(I) as the product of c<sub>j</sub> on I and s<sub>j</sub> elsewhere. The magnitude on arm i is at least (b − 1)m({i}) t² A(t)².')
table([('Pulse duration','Arm 1 increase','Arm 2 increase','Arm 3 decrease'),
       ('1','5.00 × 10⁻⁸','4.53 × 10⁻⁸','9.08 × 10⁻⁸'),
       ('4','7.80 × 10⁻⁷','7.07 × 10⁻⁷','1.41 × 10⁻⁶'),
       ('8','1.20 × 10⁻⁶','1.09 × 10⁻⁶','2.19 × 10⁻⁶')],[122,123,125,U-370],row=21)
p('The entries are conservative lower bounds. With G alone replace sinc by one. Both estimates hold for every symmetric interaction cutoff containing b and for the infinite exchange. The sign of the change alone carries no line label.')
note('A useful control','Translate only the reader after the pulse. If its bit is on u alone, a v displacement leaves the table unchanged. A u displacement separating it from the local pulse makes the probability change zero by commutation. This uses the same preparation in each run.')
end([('Convolution bounds',write(4)),('Arithmetic window',front(7)),('Earlier experiment',front(5))])


begin(11,'Operational commutator   /   Three projective readings','One evolved reader disturbs every arm','Ask the same position question twice on arm j. In between, measure the half-window on arm i after the interaction, using the inverse to return to the original representation.')
bar(M,y,U,66,faint)
for i,(lab,sub) in enumerate([('Measure Bⱼ','Save the bit'),('Measure Xᵢ(t)','Pulse, read, reverse'),('Measure Bⱼ','Count a flip')]):
    xx=M+75+i*(U-150)/2
    text(xx,y+25,lab,'SB',10.2,ink,'center')
    text(xx,y+46,sub,'Sans',9.3,teal,'center')
arrow(M+129,M+182,y+24,orange)
arrow(R-182,R-129,y+24,orange)
y+=79
p('Write B = B<sub>j</sub> and X = X<sub>i</sub>(t). For the first outcome one and last outcome zero the middle outcomes give opposite transition vectors (1−B)XBΩ and −(1−B)XBΩ. The other flip direction is analogous. The probability is exactly')
equation(r'F_{ij}(t)=2\Vert [X_i(t),B_j]\Omega\Vert^2.',18)
heading('A lower bound for all nine choices')
p('The b component of X starts with i times the integrated exchange phase times λ[B<sub>i</sub>(z) − B<sub>i</sub>(bz)]. Commuting with B<sub>j</sub> adds its endpoint difference. On the common crossing set both have magnitude one. The higher commutators have up to 2<super>n</super> words per tuple. Thus the following is a lower bound on the directed amplitude divided by t.')
equation(r'A_*(t)=\lambda\,{\rm sinc}(\beta t/2)-2Lt-\frac{4SMt^2}{3(1-Mt/2)}.',16.5)
p('The reverse component has the same magnitude by adjunction. Its mass is b times the forward mass. All remaining squared terms are nonnegative by the diagonal reference. Use the crossing product on page 10, counting a repeated index only once.')
equation(r'F_{ij}(t)\geq 2(1+b)\,m(\{i,j\})\,t^2 A_*(t)^2.',17)
note('Uniform result','For 0 &lt; t ≤ 1 the probability exceeds 2.3 × 10<super>−7</super> t². Up to t = 8 it exceeds 7.8 × 10<super>−8</super> t². At t = 8 the sharper direct evaluation gives more than 5.0 × 10<super>−6</super> for every ordered pair.')
p('This test uses ideal Lüders instruments. Reversing the pulse or measuring X directly requires control. The unmodified one-time probabilities on page 10 need no such reversal.')
end([('Directed labels',write(5)),('Return and reset',rec(3)),('Coherent controls',write(3))])


begin(12,'Localization consequence   /   One reader, two measured directions','When the reader must use both lines','Suppose the cut data have identified at least one nonconstant position bit purely on u and another purely on v. Assume the three bits and the evolved reader are local in a common bounded product rectangle.')
p('Choose any of the three evolved readers and keep that choice fixed. The measured flip rates for that reader are positive against both position bits at the original cut. A reader supported only on u would commute with the v bit, and conversely. This proves that the evolved reader uses both directions.')
table([('Repeated bit','At alignment','Reader moved past u','Reader moved past v'),
       ('Purely on u','Positive flip','Zero','Unconstrained'),
       ('Purely on v','Positive flip','Unconstrained','Zero')],[103,105,142,U-350],right=[],row=23)
p('A displacement past the indicated interval separates that projected coordinate. The corresponding bit then commutes with every slice of the reader by locality. When each bit and the reader have their own known intervals, the nonzero results force overlap on the respective axes. This uses no promise about the rest of any record.')
heading('A displacement bound in a prepared state')
p('Let Y be the displaced X commuting with B. First read B without retaining its outcome. In this state the probability of a mismatch between subsequent tests X and Y obeys')
equation(r'\sum_{C=B,\,1-B}\Vert(X-Y)C\Omega\Vert^2\ \geq\ \sum_{C=B,\,1-B}\Vert(1-C)XC\Omega\Vert^2=\frac{F_{ij}}{2}.',15.3)
p('Projecting onto the opposite B branch removes Y and gives the inequality. The lower bound is above 2.5 × 10<super>−6</super> on each named direction at t = 8. The two tests can use different first measurements. The state after the first reading matters for this estimate.')
note('Precisely what has been located','This determines the directional participation of X and gives a noncommuting write and read test on each occupied axis. The original read effect, the physical switching equipment and the individual arithmetic transitions need not share this assignment.',True)
p('If only a single position bit is known to be pure, this argument establishes one direction. Two proper families of cuts alone do not supply a pure bit of substantial weight on each.')
end([('Earlier two-line criterion',rec(16)),('Conditional assignments',write(10)),('Operational limits',write(9))])


begin(13,'Nonuniqueness I   /   All position histories held fixed','A transition can change its direction','Grant both cut families as fixed operators in the same ambient product net. Even grant every joint rational term separately. There is still freedom in assigning individual coherent transitions.')
p('Put the first two records on u and the third on v. Let H be the parity of the sum of the 2-adic valuations on the first two records, taking values ±1. Let S be the sign of the leading nonzero 3-adic unit digit on the third. Values on the null sets of zero coordinates are immaterial.')
equation(r'H=(-1)^{v_2(y_1)+v_2(y_2)},\qquad S=\chi_3(y_3),\qquad \chi_3(1)=1,\quad\chi_3(2)=-1.',15.1)
p('Here the last two values refer to the unit modulo three. Its sign is fair under the third state, since the window restricts only valuations. H acquires twice the same valuation increment along every joint exchange. S is unchanged by multiplication by a square. Both signs commute with every J<sub>q</sub>.')
heading('Conjugate the record embeddings')
equation(r'W=\frac{1+H}{2}\otimes 1+\frac{1-H}{2}\otimes S,\qquad \widetilde\iota(A)=W\iota(A)W^*.',17)
p('The signs are in the original arithmetic product. The self-adjoint unitary W centralizes the product density and fixes the position algebra pointwise. It fixes G, K and the position observables evolved under K at every duration. Hence products of any cut translates of these operators also agree exactly. The ambient translations are held fixed throughout.')
p('An individual b = 3/2 step on the first arm changes the parity H. In the first placement it acts only on u. Its image in the second placement is')
equation(r'W(w_b^{(1)}\otimes 1)W^*=w_b^{(1)}\otimes S.',18)
note('Same observations, different records','The projection directions, their joint histories and the common exchange remain identical. One arithmetic record is purely on u in the first placement and uses both lines in the second. This example needs no added external sign. It does not move a nonconstant pure position bit to the opposite axis.',True)
end([('Conserved signs',origin(3)),('Earlier placement freedom',rec(12)),('Original exchange',write(2))])


begin(14,'What would distinguish the two realizations?   /   Coherent access','A test that sees the hidden sign','The unseen part of the first record has substantial weight. Changing its location is detectable if an individual transition can be compared with a cut.')
p('Take the self-adjoint contraction C = (w<sub>b</sub> + w<sub>b</sub>*)/2 on arm one. Before the change it is invariant under the v translations. Afterwards it becomes C tensor S. Since S has zero mean and square one, the noninvariant v weight is now')
equation(r'\Vert (1-\mathbf{1}_{\{0\}}(P_v))(C\otimes S)\Omega\Vert^2=\psi(C^2)=\frac{1+b^{-1}}{4}\psi(P_b)>0.169.',17)
p('The last identity uses the two diagonal terms in C². No position-only comparison on page 13 can constrain this difference. A channel that measures the individual transition coherently and compares it to the independently moved copy would be additional data.')
heading('A sufficient family of measurements')
p('Suppose that in addition to the original position observables the real quadrature of every required single-arm rational transition is accessible. The ordered two-point version of the zero criterion extends to any self-adjoint operator, by testing the squared norm of the translated difference on Ω.')
equation(r'e^{iuR} C_q e^{-iuR}=\frac{q^{-iu}w_q+q^{iu}w_q^*}{2},\qquad C_q=\frac{w_q+w_q^*}{2}.',16.5)
p('With u log q = π/2 the missing imaginary quadrature follows. Thus if the full position algebra and each such C<sub>q</sub> are fixed by one translation, their generated arithmetic factor is fixed by that translation. Normal closure is enough for exact identification.')
heading('Why measuring more joint transitions does not supply this')
p('Products of positions and joint exchanges have only degrees (r,r,1/r²) before taking any external slices. Each single-degree projection is normal, so strong bounded limits cannot create a missing degree. A first-arm shift has degree (b,1,1). Extracting it by slicing with already identified full arms presupposes part of the structure at issue.')
note('Scope of the ambiguity','A record equipped with separately addressable coherent arrows permits strictly more tests. Even then, rare arrows need not have a common positive weight over an increasing list of labels.',True)
end([('Arithmetic phases',rec(2)),('Individual generators',rec(9)),('Interaction slices',detect(13))])


begin(15,'Nonuniqueness II   /   Strength of an occupied direction','A second line of arbitrarily small weight','An exact second direction can be weak for every original position test. First consider a simple placement, then use a real cell of the original trace record to generate the second cut itself.')
p('Use two copies of the same apparatus, one per line, with the prescribed reference law on each. Let D be an independent projection on u with probability ε strictly between zero and one. For any logical observable A use the embedding')
equation(r'\Pi(A)=(1-D)A_u\otimes 1+D\otimes A_v.',18)
p('Each component is a unital representation on its own block. Products, reference expectations and internal dynamics transported by Π are unchanged. In particular the exchange and any of its internal position histories have the same arithmetic statistics.')
heading('Compare with the v cut')
p('For a position projection B the directional mismatch is exactly ε times the mismatch of the pure v copy. This holds at every displacement. The same identity applies to any projection obtained from B by the internal evolution.')
equation(r'D_v^{\Pi(B)}(a)=\epsilon\,D_v^{B_v}(a)\leq\epsilon.',18)
p('Yet at the operator level, averaging its u translates gives the following weak limit in the product current model.')
equation(r'\lim_{A\to\infty}\frac{1}{A}\int_0^A\!{\rm Ad}\,T_u(a)(\Pi(B))\,da=(1-\epsilon)p\,1+\epsilon B_v.',16.6)
p('For a u-local operator, far translates commute with every fixed bounded u interval. Weak cluster points are scalar by irreducibility of the union, and the vacuum fixes the scalar. Apply this to each of the two coefficients.')
table([('Weight ε','Raw mismatch at most','Gain to recover B on v'),
       ('1/4','0.25','4'),
       ('1/256','0.00390625','256'),
       ('1/1,048,576','0.000000954','1,048,576')],[129,178,U-307],row=21)
p('The projection can therefore be recovered algebraically for every nonzero ε. The inverse operation is poorly conditioned for small ε. This first example uses an independent control. The next construction identifies a pure v probe directly among the original positions.')
end([('Interval embedding',detect(20)),('Earlier weak placement',write(12)),('Current multiplicity',em(17))])


begin(16,'A cut generated by an original event   /   The tracial arm','Send one arithmetic cell to the other line','Use the second arm with its original trace. Take N ≥ 2 equal-probability real position cells with the first cell at the top of the window. The first shell has full finite-coordinate measure.')
equation(r'p_0=\mathbf{1}_{\{x>1-V/N\}},\qquad \tau(p_0)=1/N.',18)
p('Complete the partition by real quantiles. Equal-trace projections in the finite factor give matrix units. Identify this arm with M<sub>N</sub> tensor its first corner, with normalized product trace. Every original position projection commutes with the cells and therefore has a block diagonal form with entries B<sub>k</sub> in that corner.')
heading('A reversible placement preserving the whole record')
p('Place the matrix index k on v. Place the corner and a tracial auxiliary index j taking N−1 values on u, with independent vacuum restrictions as in the earlier local embedding. Use this permutation of basis states to conjugate the representation tensored with the auxiliary identity.')
equation(r'(0,j)\longmapsto (0,j),\qquad (k,j)\longmapsto (j,k)\quad (1\leq k,j\leq N-1).',16)
p('The permutation preserves the product trace and defines the embedding on every coherent matrix entry. Keep the first and third arms on u. With e the zero-index projection on v, each original position event, including joint events, now has the following form for two projections on u.')
equation(r'\Pi(B)=B_0\otimes e+B_1^{\rm rest}\otimes(1-e),\qquad \Pi(p_0)=1\otimes e.',16)
p('The second coefficient uses the j-indexed blocks. Therefore the change under any v translation is the product of the difference of the u projections and the difference of e and its translate. The first difference has norm at most one. The vacuum norm of the second is at most 2/√N.')
equation(r'\sup_{B\ {\rm position}}\ \sup_a D_v^{\Pi(B)}(a)\leq 4/N.',18)
note('An original projection remains visible','The cell p<sub>0</sub> itself lies entirely on v and has nonzero variance. The estimate holds for all original position events simultaneously. The auxiliary index implements a permitted placement. No arithmetic rule choosing this placement is assumed.')
end([('Real measurement',detect(13)),('Matrix units and trace',detect(20)),('Window measure',window(3))])


begin(17,'Reconstruction   /   No translation needed to isolate the rare event','Both cuts really can be reconstructed','In the example on page 16 start with the product origin wedge, its common vacuum boost and the full histories of the position measurements under that boost. No displaced translation is needed in this step.')
p('Place the u coefficients inside a bounded positive interval and e inside a bounded negative v interval. Let A<sub>v</sub> be generated by the boost copies of the original cell e. This is a factor on its observed space. Indeed modular restriction identifies its vacuum flow with the restricted boost. A central element is fixed by that flow. A dilation-invariant vector is translation invariant by scaling the displacement to zero, hence is a vacuum multiple on the v line. Separation proves factoriality.')
p('Both e and 1−e have full central support in A<sub>v</sub>. Multiplying a position by e isolates B<sub>0</sub> tensor e. The weak span of A<sub>v</sub> e A<sub>v</sub> contains the identity. The observed algebra therefore contains B<sub>0</sub> tensor 1 and likewise the other coefficient. The full boost history is exactly A<sub>u</sub> tensor A<sub>v</sub>, with A<sub>u</sub> generated by the coefficient histories. It includes the first arm’s nonconstant bit.')
heading('Recover a nested cut on each observed factor')
p('For each side take its initial probe algebra C, orient the scale parameter to contract towards zero for negative values, and form')
equation(r'\mathcal{A}=\bigvee_s C_s,\quad \mathcal{P}=\bigvee_{s\leq0}C_s,\quad N=\mathcal{A}\cap\mathcal{P}^\prime.',16.7)
p('The ambient exterior beyond the bounded interval commutes with the past and has cyclic vacuum. The history theorem gives a standard half-sided inclusion on the observed space. Reflect the left ray, reversing the modular sign. The inclusion is proper. Otherwise the past would be central and, by scaling, all copies would be central, contrary to factoriality and a nonconstant bit.')
p('The two reconstructed groups act on separate observed factors. The 4/N bound still holds because only the product state and invariance of the vacuum were used. At its own intrinsic step the seed e lies in the gap A<sub>v</sub> intersected with N′. All translates by at least one step into the exterior commute with e.')
note('Calibration limit','The construction uses the chosen continuous placement. The recovered groups need not equal independently marked physical translations. The bound holds for the recovered groups as well as the original ambient ones.',True)
end([('History theorem',cut(3)),('Intrinsic step',cut(4)),('Exterior witness',cut(11)),('Modular restriction',takesaki)])


begin(18,'Resolution   /   What survives a change of precision?','An intrinsic unit and a fixed experiment','The two-step test has an intrinsic form for a half-sided inclusion generated by the histories of its own probes. It does not require a prior assignment of a physical length.')
heading('A seed lies within one step of its own cut')
p('In the inward orientation write A(a) for the recovered translates of A, with A(1) = N. Since the initial probe algebra C commutes with N, a projection B in C commutes with its own translate for every a ≥ 1. Moreover the translated tail is scalar. Each C<sub>s</sub> commutes with A(exp s) by affine covariance. An element in all A(a) for a &gt; 0 therefore commutes with all generators of A. Use factoriality as on page 17.')
p('Weak limits of ergodic averages of inward translates of any bounded observable of A lie in that tail, since any initial finite segment has vanishing weight. Applying the averages to Ω and using cyclicity shows that the only translation-invariant vectors are vacuum multiples. Page 5 therefore applies with ℓ = 1. For the original rare cell we get')
equation(r'\frac{1.81}{N}\left(1-\frac{1}{N}\right)<D_v(2)\leq \frac{4}{N}.',18)
p('The response is of precise order 1/N in this family. The left side measures the cell on its own recovered line. The example varies the placement with N.')
heading('Refining a single apparatus is different')
p('If two fixed groups act nontrivially on the cyclic space of the position histories, each must move some position generator. Otherwise affine covariance fixes every boost copy under that group and cyclicity makes it trivial. A nonzero mismatch at a fixed setting remains available to every finer experiment that retains that test.')
p('For projections B and B′ compared at the same displacement, the reverse triangle inequality gives a useful continuity estimate.')
equation(r'|\sqrt{D_j(B,a)}-\sqrt{D_j(B^\prime,a)}|\leq 2\Vert(B-B^\prime)\Omega\Vert.',16)
p('For commuting position events the last norm is the square root of the probability of their symmetric difference. This gives stability for approximating binary projectors. A fine measurement that distinguishes subcells uses several Kraus operators inside a coarse outcome. Forgetting the subcell can change subsequent read probabilities.')
end([('Affine step',cut(4)),('History algebra',cut(3)),('Weak tails',cut(17))])


begin(19,'Scope   /   How strong are the counterexamples?','Changing the observable or the field','Two refinements of the conclusions are important when interpreting “each record” and “each direction” in an experiment.')
heading('The rare placement can suppress even evolved probes')
p('Consider the full placement on page 16 with the ambient v group acting on the complete apparatus. Put P = Π(p<sub>0</sub>). On the logical product let C be the trace square norm of the reference density. It is finite. The arithmetic single-arm squared norm is V times the sum of 1/L<sub>m</sub> divided by Z². The trace arm contributes a factor one.')
p('For any logical contraction A, write A also for its image. Since the product trace of A*PA is at most 1/N, the reference state gives')
equation(r'\Vert PA\Omega\Vert^2=\rho(A^*P A)\leq C/\sqrt{N},\qquad \Vert AP\Omega\Vert\leq 1/\sqrt{N}.',16)
p('On the complementary block the index swap places the whole compressed operator on u. Thus (1−P)A(1−P) = Y tensor (1−e) for a contraction Y. Replacing 1−e by 1 costs at most 1/√N on Ω. For a logical projection, comparing with this v-invariant operator gives')
equation(r'D_v(A,a)\leq 4\left(\sqrt{C}\,N^{-1/4}+2N^{-1/2}\right)^2.',17)
p('This weaker rate holds for every internally evolved position as well. The estimate uses an action extended to all these operators. The cuts reconstructed solely from position histories on page 17 are guaranteed only on their own observed spaces.')
heading('A common field with reciprocal translations')
p('In the other earlier model a single current has positive one-particle generators p and κ/p. Their second quantizations each have just the vacuum at zero. For every nonconstant local projection with separating vacuum, the mean half-mismatch on <i>each</i> direction is p<sub>B</sub>(1−p<sub>B</sub>) by page 6. No such bit occupies only one line.')
note('No conflict with the previous small-interval result','That bound concerns the mean commutator of two different edge observables in a fixed state as both intervals shrink. Here a single projection is compared with its own arbitrarily distant translates. Neither test fixes a physical metric.',True)
end([('Density bound',rec(10)),('Reciprocal translations',paired(3)),('Edge estimate',write(17)),('Energy cost',write(18))])


begin(20,'Verification   /   What is certified and what is illustrative','Checks on the constants and instruments','The rational enclosures use the arithmetic window. A second noncommuting finite model tests the branch probabilities and the ambiguity directly, with its own exchange weights.')
heading('Upper bounds on all neglected labels')
p('For q = a/d &gt; 1 in lowest terms one has h<sub>q</sub> ≤ 1/(Va) from divisibility by d and the real width. Sum both orientations through numerator 32. For the omitted terms the total is at most 1/(V³ · 32²) and the largest entry is at most H = 1/(V³ · 33<super>4</super>). Add MH to the sum of squares and 2MH to the pair sum on page 10.')
p('The shared routine encloses shell integrals through shell 64 with rational endpoints and integer rounding of logarithms. At t ≤ 8 one has βt/2 &lt; 1.622. Use the alternating lower polynomial 1 − x²/6 + x<super>4</super>/120 − x<super>6</super>/5040 for sinc. The rate bounds decrease throughout the interval. At eight the directed commutator rate exceeds 0.0032248. The smallest crossing mass, for arms 1 and 2, exceeds 0.0015046.')
heading('Independent time evolution of a finite system')
p('Use labels 1, 3/2, 9/4, 27/8, 2 and 3. Use the labels divided by four as positions for the first two arms and their squares divided by twelve for the third. Use inverse-position weights on one and three, uniform weights on two. Take each exchange strength to be the cube of the fraction of allowed first-arm starts. The following are the computed flip probabilities at duration eight.')
table([('Evolved reader','Repeat arm 1','Repeat arm 2','Repeat arm 3')]+[('Arm '+str(i),*[f"{float(r['flip']):.7f}" for r in data('graph') if r['duration']=='8' and r['read']==str(i)]) for i in range(1,4)],[133,122,122,U-377],row=22)
p('The checks compare forward probability changes with paired transitions, four flip branches with the commutator formula, and both sign blocks of the unchanged dynamics. They verify the placement permutation and enumerate all subsets of the N cells for 2 ≤ N ≤ 8.')
p('Matrix tolerances do not certify the arithmetic bounds. The uniform infinite-dimensional assertions depend on the proofs and rational estimates.')
end([('Earlier sums',write(4)),('Shell enclosures',rec(17)),('Previous matrix model',write(20))])


begin(21,'Answer   /   Which inferences are intrinsic?','The measured bit and the whole record','Once the two modular comparisons act on the same observed algebra, they supply a direct test of position support. Several stronger conclusions require distinct hypotheses.')
table([('Question','Answer under the stated data','Pages'),
       ('Which direction moves a bit?','An exact test on each named axis','4'),
       ('Is a pure bit detectable?','A finite gap at two interval widths','5–8'),
       ('Does one pulse move all bits?','Yes, uniformly in the rational cutoff','9–10'),
       ('Can one reader use both axes?','Yes, with a pure bit on each axis','11–12'),
       ('Do positions locate every arrow?','A conserved sign hides the difference','13–14'),
       ('Must both cut signals be large?','A proper cut can have a rare seed','15–17'),
       ('Does a fixed test survive?','Yes, if retained through refinement','18'),
       ('Are line factors obligatory?','The reciprocal field has different tests','19')],[196,246,U-442],right=[2],row=23)
heading('What the arithmetic calculation actually contributes')
p('The half-window bit has substantial, explicitly known variance. The three-arm exchange has oriented transition probabilities, and its evolved reader disturbs every one of these bits. The conditional conclusion about a common reader therefore uses the same interaction throughout. It does not require choosing a tensor division of entire records first.')
p('The model still permits the two directions to be represented very unequally in the original probabilities. Exact algebraic generation tolerates arbitrarily small weights. If each apparatus is held fixed, access to any particular nonzero test survives further precision that keeps the test available.')
note('Next question','Can the arithmetic dynamics make an individual coherent transition observable relative to both cuts, while preserving a fixed fraction of each direction’s position variance in the original preparations?')
p('The first part would test the hidden sign. The second would rule out the rare-cell construction. Even a successful answer would leave the identification of physical lengths, total energy and transverse location as separate steps towards a physical Bekenstein bound.')
end([('Starting criterion',write(21)),('Independent calibration',cut(18)),('Physical radius',paired(11)),('Null information',bound(3))])
c.save()
with fitz.open(tmp/'body.pdf') as pdf:
    for pg,rect,data in formulas:
        with fitz.open(stream=data,filetype='pdf') as src:
            pdf[pg].show_pdf_page(rect,src,0)
    pdf.save('cut-response.pdf',garbage=4,deflate=True,use_objstms=1)
with fitz.open('cut-response.pdf') as pdf:
    for pg in pdf:
        assert len(pg.get_links())>=3 and '\ufffd' not in pg.get_text()
        assert all(ch[1] for span in pg.get_texttrace() for ch in span['chars']),pg.number+1
scratch.cleanup()
