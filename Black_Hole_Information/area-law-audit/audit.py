from pathlib import Path
from math import log, sqrt
import io, os
os.environ['MPLCONFIGDIR']=str(Path('mpl').resolve())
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
c=canvas.Canvas('body.pdf',pagesize=A4)
c.setTitle("Does Adelic ATG predict horizon entropy?")
c.setAuthor("Adelic ATG · black hole information audit")
c.setSubject('Testing the semiclassical area law against the physical probe and spectral calibration')
M=48; R=W-M; U=R-M
ink='#142D42'; teal='#096B63'; orange='#97411F'; grey='#435E70';line='#C9DAD9';pale='#EDF6F4';faint='#F5F7F9';light='#F9EFE8'
formulas=[]
url='https://github.com/johnjanik/Adelic_ATG/blob/8a1a38a3b4674dc0210cb537c2d02ca506607885/'
def repo(target,pg):
    if type(target)==int:
        folder={1:'',7:'sufficiency/',9:'stability/',14:'visibility/'}[target]
        file='Black_Hole_Information/'+folder+'bhi-%02d.pdf'%target
    else:file='atg/'+target+'/atg-'+target+'.pdf'
    return url+file+'#page='+str(pg)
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
    text(R,36,'AREA LAW AUDIT     •     %02d  /  05'%i,'SB',8.1,grey,'right')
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
    print('End page',page,round(y,1),'limit 762')
    segment(M,770,R,770)
    x=M
    for label,target in links:
        ww=text(x,787,label,'Sans',8.25,teal)
        segment(x,789,x+ww,789,teal,.4)
        c.linkURL(target,(x,H-792,x+ww,H-777),relative=0)
        x+=ww+14
    text(M,807,'Research check    /    Semiclassical Einstein gravity in four dimensions','Sans',8.1,grey)
    text(R,807,'Adelic_ATG   8a1a38a','Mono',8.1,grey,'right')
    c.linkURL('https://github.com/johnjanik/Adelic_ATG/tree/8a1a38a3b4674dc0210cb537c2d02ca506607885',(R-104,H-812,R,H-797),relative=0)
    c.showPage()
bek='https://doi.org/10.1007/BF02757029'
haw='https://doi.org/10.1007/BF02345020'
wald='https://arxiv.org/abs/gr-qc/9912119'

begin(1,'01    /    Physical requirement','Does Adelic ATG predict horizon entropy?',
      'The test is whether the theory independently computes a horizon area and an entropy whose ratio has the Einstein value for large, stationary black holes.')
note('Verdict   /   The present model does not pass',
     'The existing calculations give an information rate and a conditional match for a nonrotating black hole. They supply no intrinsic event horizon, area observable or identification of its thermodynamic states. A complete black-hole theory needs all three.',True)
heading('What the 1972 paper actually assumes')
p('Bekenstein writes <i>S</i><sub>bh</sub> = η <i>k</i><sub>B</sub> <i>A</i>/<i>ℓ</i><sub>P</sub><super>2</super> with an undetermined dimensionless constant of order one. His Eq. (1), p. 738, motivates linearity by requiring the sum for several holes to depend only on total horizon area. The generalized second law concerns the sum of exterior and black-hole entropy.')
p('For independent holes, an additive, nondecreasing function of total area obeys <i>f</i>(<i>A</i> + <i>B</i>) = <i>f</i>(<i>A</i>) + <i>f</i>(<i>B</i>). Applying this to rational multiples and then using monotonicity forces linearity. This argument presupposes an area and the dependence on it. Additivity alone leaves η free.')
heading('What fixes the coefficient')
p('For nonextremal stationary black holes in Einstein gravity, the gravitational first law and Hawking temperature imply the following at fixed charge and angular momentum. The middle equality uses units with <i>G</i> = <i>c</i> = <font name="Math">ℏ</font> = <i>k</i><sub>B</sub> = 1, and κ denotes the surface gravity.')
equation(r'dS=\frac{dM}{T_{\rm H}}=\frac{\kappa\, dA/(8\pi)}{\kappa/(2\pi)}=\frac{dA}{4}.',17)
p('With conventional units restored, the leading entropy and its value in bits are')
equation(r'\frac{S_{\rm BH}}{k_{\rm B}}=\frac{A}{4\ell_{\rm P}^2},\qquad I_{\rm BH}=\frac{A}{4\ell_{\rm P}^2\ln 2},\qquad \ell_{\rm P}^2=\frac{\hbar G}{c^3}.',16)
note('How to interpret this result','A physical proposal that gives the wrong leading area dependence is excluded. The present framework leaves the physical observables unspecified. Its arithmetic results survive, while the proposed identification with black-hole physics remains unestablished.')
p('The weak-gravity Bekenstein bound constrains entropy at a given energy and size. It cannot establish equality at a horizon. Wald gives the first law, area formula and Hawking temperature in Eqs. (5), (9) and (10).',dy=0,size=11.4,lead=14.4)
end([('Bekenstein (1972), p. 738',bek),('Hawking (1975)',haw),('Wald, Eqs. (5), (9), (10)',wald),('Foundations 15, p. 1',repo('bekenstein',1))])

begin(2,'02    /    Energy and state counting','The Schwarzschild fit and its limits',
      'Grant the Schwarzschild mass–area relation as an external input. Even then, the result depends on which arithmetic labels count as states and how energy is calibrated.')
heading('The coefficient in the earlier comparison')
p('Let <i>U</i> be the physical energy of one ATG unit and <i>E</i><sub>P</sub> the ordinary Planck energy. At arithmetic level <i>k</i>, the maximum information needed to select a single prime flip is <i>I</i><sub>k</sub> = 2<i>k</i> − log<sub>2</sub>(2<i>k</i>) + <i>o</i>(1) bits. In the first real band the reference energy is <i>E</i><sub>k+1</sub> = ½ + <i>t</i>(√(<i>k</i> + 1) − 1).')
equation(r'\lim_{k\to\infty}\frac{I_k}{E_{k+1}^2}=\frac{2}{t^2},\qquad I_{\rm BH}=\frac{4\pi}{\ln 2}\left(\frac{U E_{k+1}}{E_{\rm P}}\right)^2.',16.2)
p('The second expression uses the Schwarzschild radius and the area law. Equating the coefficients gives <i>tU</i>/<i>E</i><sub>P</sub> = √(ln 2 / (2π)) ≈ 0.332141. At <i>t</i> = 2<super>−20</super>, the first limit is 2<super>41</super> bits per squared ATG unit. Matching it requires <i>U</i> ≈ 348,275.33 <i>E</i><sub>P</sub>. This uses the desired result to set the scale.')
heading('Hold the energy unit fixed after fitting once')
table([('Test on the one-flip labels','Limit of I / I(BH)','Implication'),
       ('Reference slope, fitted unit','1','Match by calibration'),
       ('Half the slope, same unit','4','Coefficient changes'),
       ('Fourth-root growth, same unit','Diverges','I grows as area squared')],[201,104,U-305],right=[1],row=23)
p('These alternatives preserve the transverse point metric, Clifford phase, Fourier self-duality and winding pairing in the scalar family of Foundations 14. The fourth-root law changes the operator domain. The fixed compressed product of Foundations 18 does constrain the leading slope, once its marked energy is supplied. It gives no value of <i>U</i> in Planck units.')
heading('Hold the reference spectrum fixed instead')
p('For the thermal sampling experiment in Foundations 16, p. 7, typical single-flip information divided by the fitted area entropy tends to zero in probability. The entropy of the full graded block conditional on its label gives a ratio of 2 ln 2 ≈ 1.3863. The choice of ensemble matters even at leading order.')
note('Direct counting also needs a prescription','Below energy <i>E</i>, the number of distinct index energies grows as <i>E</i><super>2</super>. Its logarithm grows as 2 ln <i>E</i>. Each unregulated index level has infinite multiplicity. A black-hole ensemble still has to be selected.')
end([('Foundations 14, pp. 1–3',repo('growth',1)),('15, pp. 1–4',repo('bekenstein',1)),('16, pp. 7–8',repo('thermal',7)),('18, p. 17',repo('unbounded',17))])

begin(3,'03    /    Geometry','Two tests an energy fit cannot settle',
      'The first test uses the spin dependence in the supplied paper. The second asks whether the transverse metric itself can measure a classical horizon cross-section.')
heading('Same mass, different area')
p('Set the charge to zero in Bekenstein’s footnote 4 on p. 738. For mass <i>M</i> and angular momentum <i>J</i>, write <i>a</i><sub>*</sub> = <i>cJ</i>/(<i>GM</i><super>2</super>). Kerr geometry gives')
equation(r'\frac{A(M,J)}{A(M,0)}=\frac{1+\sqrt{1-a_*^2}}{2}=\frac{S_{\rm BH}(M,J)}{S_{\rm BH}(M,0)}.',16)
y+=3
for z,ratio in [(0,1),(.6,.9),(.8,.8),(.96,.64)]:
    text(M+4,y+10,'Spin  '+format(z,'.2f'),'Sans',9.2,ink)
    bar(M+81,y,343,11,pale)
    bar(M+81,y,343*ratio,11,orange if z==.8 else teal)
    text(R-4,y+10,f'{ratio:.0%}','SB',9.5,ink,'right')
    y+=21
y+=2
p('The bars show the area relative to the nonrotating hole. At spin 0.8 the required entropy drops by 20%. A prescription depending only on total mass gives exactly the same answer for both holes. No recalibration by a common scalar can fix this. A theory with a distinct angular-momentum sector could pass this test.')
heading('A direct obstruction in the ATG point metric')
p('Consider the expectation states indexed by adèles, with the transverse distance of Foundations 14, p. 2. Every finite-place projection is continuous and takes values in a totally disconnected field. Each connected set therefore has fixed finite coordinates. A nontrivial connected set projects onto a real interval containing a segment of length <i>L</i> &gt; 0.')
p('For real separations 0 &lt; |<i>x</i> − <i>y</i>| &lt; 1 the distance on this set is 1/(1 − ln |<i>x</i> − <i>y</i>|). A set of positive metric diameter <i>r</i> &lt; 1 projects onto a set of diameter at most exp(1 − 1/<i>r</i>). For any countable cover with diameters at most δ &lt; 1, omit zero-diameter terms and obtain')
equation(r'L\ \leq\ \sum_i e^{1-1/r_i}\ \leq\ \left(\sup_{0<r\leq\delta}\frac{e^{1-1/r}}{r^2}\right)\sum_i r_i^2.',16)
p('The supremum tends to zero with δ. Thus every such connected set has infinite two-dimensional Hausdorff measure. A constant conversion to physical lengths preserves this obstruction.')
note('Scope of the exclusion','This argument applies to the stated metric on adèle-labelled expectation states. It leaves open a different metric on a space of collective states or a geometric limit in which both the surface and its area are derived.')
end([('Bekenstein, p. 738, footnote 4',bek),('Foundations 14, p. 2',repo('growth',2)),('BHI-01, p. 3',repo(1,3))])

begin(4,'04    /    The actual probe','What the replica entropy measures',
      'A direct calculation gives a numerical target for any future identification of the arithmetic probe with black-hole microstates. It also identifies what is still missing.')
heading('Separate state entropy from entropy gain')
p('Let <i>q</i> be an odd number of surviving binary records, with <i>m</i> = (<i>q</i> − 1)/2 zeros and <i>d</i> = binom(<i>q</i>, <i>m</i>) words. The conditioned density is ω<sub>xy</sub> = γ<super>Ham(x,y)</super>/<i>d</i>, where γ = 1/(24<i>V</i><super>2</super>) ≈ 0.114817 and <i>V</i> is the arithmetic window volume. Write <i>s</i>(ω) = −Tr(ω ln ω) in nats.')
p('BHI-14 studies the change χ = <i>s</i>(<i>T</i>ω) − <i>s</i>(ω) under a channel <i>T</i>. This can vanish while the entropy of the input grows. BHI-07, p. 27, gives the leading input entropy per record. The refinement on the next page yields, for this fixed γ,')
equation(r's(\omega_q)=(0.6865411548\ldots)\,q-(1.9734690165\ldots)+o(1).',16)
table([('Survivors q','s(ω) in nats','s(ω) / q','s(ω) − q h(p)'),
       ('31','19.50245','0.629111','−1.780325'),
       ('511','348.80228','0.682588','−2.020248'),
       ('8,191','5,621.48277','0.686300','−1.975831'),
       ('131,071','89,983.66209','0.686526','−1.973615'),
       ('524,287','359,942.62895','0.686537','−1.973506')],[110,146,111,U-367],right=[0,1,2,3],row=21)
p('These values use the multiplicities and eigenvalues on the central weight slice. Direct diagonalization through 11 records and the independent incidence formula through 127 records reproduce the selected small-size tests.',size=11.6,lead=14.7)
heading('The area an independent geometry would have to give')
p('If this state alone accounts for the leading horizon entropy, put <i>p</i> = (1 − γ)/2 and <i>h</i>(<i>p</i>) = −<i>p</i> ln <i>p</i> − (1 − <i>p</i>) ln(1 − <i>p</i>). The necessary large-hole condition becomes')
equation(r'\lim_{q\to\infty}\frac{A_q}{q\,\ell_{\rm P}^2}=4 h(p)=2.746164619\ldots\, .',16.5)
note('A testable number, conditional on the choice of state','The entropy amounts to 0.990470 bits per record. Assigning the area for one full bit to every record would miss the leading entropy by about 0.95%. Defining each record to have precisely the required area would only fit the answer.')
p('A record counts a replicated measurement. The current construction supplies no rule identifying it with a patch of an event horizon. The constant term above describes the arithmetic state alone.',dy=0,size=11.5,lead=14.5)
end([('BHI-07, pp. 26–27',repo(7,26)),('BHI-09, pp. 9, 14',repo(9,14)),('BHI-14, pp. 2, 8–10',repo(14,2))])

begin(5,'05    /    Technical check','Entropy through the constant term',
      'This computation refines the central-weight result for a fixed 0 &lt; γ &lt; 1. Its asymptotic statement concerns arithmetic records and makes no gravitational assumptions.')
heading('1    Compare the spectral weights with a binomial law')
p('Use the notation of page 4. In degree <i>i</i> = 0,…,<i>m</i>, let <i>r</i><sub>i</sub> = binom(<i>q</i>,<i>i</i>) − binom(<i>q</i>,<i>i</i> − 1), taking negative lower indices as zero. Write <i>b</i><sub>i</sub> for the eigenvalue of <i>d</i>ω, <i>B</i><sub>i</sub> = (1 + γ)<super>q−i</super>(1 − γ)<super>i</super> and <i>a</i> = 2γ/(1 + γ)<super>2</super>. BHI-09, p. 14, gives')
equation(r'\frac{b_i}{B_i}=\int_{-\pi}^{\pi}[1-a(1-\cos\theta)]^{m-i}\frac{1+\gamma\cos\theta}{1+\gamma}\frac{d\theta}{2\pi}.',15.3)
p('As <i>m</i> − <i>i</i> grows this integral is asymptotic to 1/√(2π<i>a</i>(<i>m</i> − <i>i</i>)). Rescale θ by 1/√(<i>m</i> − <i>i</i>) and dominate the rescaled integrand by a Gaussian using 1 − cos θ ≥ 2θ<super>2</super>/π<super>2</super>. Uniformly for |<i>i</i> − <i>pq</i>| ≤ <i>q</i><super>2/3</super>, this gives')
equation(r'\frac{b_i}{B_i}\sim\frac{1+\gamma}{\gamma\sqrt{2\pi q}},\quad \frac{r_i}{\binom{q}{i}}\sim\frac{2\gamma}{1+\gamma},\quad \frac{d}{2^q}\sim\sqrt{\frac{2}{\pi q}}.',15.6)
p('Thus the law Pr(<i>I</i> = <i>i</i>) = <i>r</i><sub>i</sub><i>b</i><sub>i</sub>/<i>d</i> divided by the binomial law Bin(<i>q</i>, <i>p</i>) tends uniformly to one there. Globally the ratio is O(√<i>q</i>) since <i>b</i><sub>i</sub> ≤ <i>B</i><sub>i</sub>. The binomial tail beyond this window is exponentially small in <i>q</i><super>1/3</super> by the exponential moment bound. With <i>D</i> = <i>I</i> − <i>pq</i> we get E[<i>D</i><super>2</super>]/<i>q</i> → <i>p</i>(1 − <i>p</i>).')
heading('2    Recover the centering correction')
p('The normalized adjacency eigenvalue in degree <i>i</i> is 1 − 4<i>i</i>(<i>q</i> + 1 − <i>i</i>)/(<i>q</i><super>2</super> − 1). Its mean is γ<super>2</super>, since adjacent words differ in two places. Thus E[<i>I</i>(<i>q</i> + 1 − <i>I</i>)] = (<i>q</i><super>2</super> − 1)<i>p</i>(1 − <i>p</i>). Hence')
equation(r'\mathbb{E}D=\frac{\mathbb{E}D^2-pq-p(1-p)}{q\gamma+1}\longrightarrow-\frac{p^2}{\gamma}.',15)
p('Insert the central estimates in <i>s</i> = ln <i>d</i> − E ln <i>b</i><sub>I</sub>. The omitted tails give <i>o</i>(1) since |ln <i>b</i><sub>i</sub>| is O(<i>q</i>) by comparison with the extreme product eigenvalues. The logarithms of <i>q</i> cancel, giving')
equation(r's(\omega_q)=q h(p)+\ln\frac{2\gamma}{1+\gamma}-\frac{p^2}{\gamma}\ln\frac{1+\gamma}{1-\gamma}+o(1).',15.7)
note('Criterion for a successful physical interpretation','Specify the exterior and its causal horizon. Derive area and Newton’s constant independently of the entropy count. Then check the same coefficient as mass and spin vary, with one fixed prescription for the states.')
end([('BHI-09, p. 14',repo(9,14)),('Spectral recurrence',url+'Black_Hole_Information/stability/stability.py'),('Independent calculation',url+'Black_Hole_Information/sufficiency/sufficiency.py')])
c.save()
pdf=fitz.open('body.pdf')
for pg,rect,data in formulas:
    with fitz.open(stream=data,filetype="pdf") as src:
        pdf[pg].show_pdf_page(rect,src,0)
pdf.save('area-law-audit.pdf',garbage=4,deflate=True)
pdf.close()
pdf=fitz.open('area-law-audit.pdf')
for pg in pdf:
    assert len(pg.get_links())>=4
    print(pg.number+1,len(pg.get_links()),len(pg.get_text()),'unrecognized',pg.get_text().count('\ufffd'))
    pg.get_pixmap(matrix=fitz.Matrix(1.26,1.26)).save('audit-%d.png'%(pg.number+1))
