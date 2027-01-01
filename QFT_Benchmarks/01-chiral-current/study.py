from pathlib import Path
import csv, tempfile
scratch=tempfile.TemporaryDirectory(prefix='atg-qft01-')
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
c.setTitle("Reading a chiral pulse")
c.setAuthor("Adelic ATG · QFT benchmarks")
c.setSubject('A blind test of energy reconstruction from ordered current correlations')
M=48; R=W-M; U=R-M
ink='#142D42'; teal='#096B63'; orange='#97411F'; grey='#435E70';line='#C9DAD9';pale='#EDF6F4';faint='#F5F7F9';light='#F9EFE8'
formulas=[]
revision='5dd60f41699919aa040627118f4f4a0802a9b3d6'
url='https://github.com/johnjanik/Adelic_ATG/blob/'+revision+'/'
def note_link(name,page_num):
    if name in ('emergence','bekenstein','growth','modular','marking','inclusions','replicas','preparation','compatibility'):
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
    assert c.getPageNumber()==i
    page=i
    c.bookmarkPage('p'+str(i));c.addOutlineEntry(title,'p'+str(i),level=0)
    text(M,36,'ADELIC  ATG     /     QFT BENCHMARKS     /     01','SB',8.1,teal)
    text(R,36,'CHIRAL CURRENT    /   %02d  OF  08'%i,'SB',8.1,grey,'right')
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
    text(M,807,'Adelic ATG   /   Reading a chiral pulse','Sans',8.1,grey)
    text(R,807,'Data   '+revision[:7],'Mono',8.1,grey,'right')
    c.linkURL('https://github.com/johnjanik/Adelic_ATG/tree/'+revision,(R-104,H-812,R,H-797),relative=0)
    c.showPage()

def data(filename):
    with open(filename+'.csv',encoding='utf8') as fd:
        return list(csv.DictReader(fd))


import math
em=lambda pg:note_link('emergence',pg)
bound=lambda pg:note_link('null-bound',pg)
mod=lambda pg:note_link('modular-response',pg)
trace=lambda pg:note_link('trace-test',pg)
file=lambda name:url+'QFT_Benchmarks/01-chiral-current/'+name
ccr='https://arxiv.org/abs/2012.14401'
gauss='https://arxiv.org/abs/1110.3234'
reg='https://github.com/johnjanik/Adelic_ATG/commit/5360fb47d70e7fd7448cc7bb22eb5f2a12f930c0'

def curves():
    global y
    rows=data("grading")
    a=[float(r["cut"]) for r in rows]
    left=M+37
    right=R-16
    xs=[left+(math.log(v)+5)*(right-left)/10 for v in a]
    def draw(vals,top,ht,lo,hi,ticks):
        pos=lambda v:top+ht*(hi-v)/(hi-lo)
        for t in ticks:
            segment(left,pos(t),right,pos(t),grey if t==0 else line,.5)
            text(left-6,pos(t)+3,f'{t:g}',"Sans",8,grey,'right')
        for i,(v,col,thick) in enumerate(vals):
            for j in range(len(xs)-1):
                segment(xs[j],pos(v[j]),xs[j+1],pos(v[j+1]),col,thick)
            if len(vals)==2 and i==1:
                for j in range(7,len(xs),13):
                    c.setFillColor(HexColor(col))
                    c.circle(xs[j],H-pos(v[j]),1.7,stroke=0,fill=1)
    bar(M,y,U,238,faint)
    text(M+10,y+16,'ENERGY PER UNIT OF LOG POSITION','SB',8,ink)
    segment(R-184,y+13,R-168,y+13,ink,2.5)
    text(R-164,y+16,'Reference','Sans',8.1,ink)
    segment(R-108,y+13,R-94,y+13,orange,1)
    text(R-90,y+16,'Reconstruction','Sans',8.1,orange)
    field=lambda key:[v*float(r[key]) for r,v in zip(rows,a)]
    draw([(field("reference"),ink,3),(field("prediction"),orange,1.)],y+25,102,0,4.7,[0,1,2,3,4])
    text(M+10,y+147,'RECONSTRUCTION MINUS REFERENCE','SB',8,ink)
    draw([(field("error"),teal,1.45)],y+154,51,-.004,.014,[0,.01])
    for i in range(-5,6):
        x=left+(i+5)*(right-left)/10
        text(x,y+216,str(i),'Sans',8,grey,"center")
    text((left+right)/2,y+232,'Log position   ln a','Sans',8,grey,"center")
    y+=249

begin(1,'The result   /   Free chiral U(1) current','Reading a chiral pulse','Can ordered arithmetic correlations reveal the energy density of a fixed coherent pulse as we move the cut of a right half-line?')
p('The reconstruction passed the prespecified numerical test. Its integrated absolute error was <b>0.383% of the reference energy</b> on the sampled interval, below the 5% target. The reader used only the vacuum covariance, first moments, cut coordinates and noise calibration. A separate calculation evaluated the source profile.')
curves()
p('Multiplying the density by the cut position a preserves the energy under each curve when the horizontal axis is ln a. The lower panel resolves the small differences between the two curves. No coefficients were fitted after the test pulse was opened.')
table([('Measurement','Reconstruction','Reference'),
       ('Weighted energy on the interior grid','8.00913','7.98259'),
       ('Position of the density peak in a','0.11943','0.12246'),
       ('Negative density estimates','2 of 399','None')],[263,124,U-387],row=22.5)
note('Scope of the result','This is a synthetic holdout in a selected Gaussian current representation. It uses 16,384 weighted rational ratios extending almost to 2<super>2048</super>. Arithmetic preparation at that scale, finite sampling error and physical units remain open.',True)
end([('Fixed protocol',reg),('Receiver',file('receiver.py')),('Predictions',file('prediction.csv')),('Scoring',file('audit.py'))])


begin(2,'Design   /   What the receiver could use','Separate preparation from prediction','We fixed one arithmetic source across the experiment. The receiver changed its accessible half-line. A separate source file supplied the calibration-independent answer used for scoring.')
heading('The source was withheld during receiver design')
p('The known family consisted of two displaced Gaussians in log position with opposite signs. The individual amplitudes, centers and widths were set in a separate file. Its digest was recorded with the evaluator in commit 5360fb4 before the file was opened. A single log Gaussian and the compact polynomial had served as design examples.')
equation(r'f(e^t)=\sum_{\ell=1}^2 A_\ell\,e^{-(t-b_\ell)^2/(2s_\ell^2)},\qquad \mathcal{E}(v)=\pi|f^\prime(v)|^2.',17.5)
table([('Disclosed after design','Amplitude','Center','Width'),
       ('First component','1.19','-0.213','1.087'),('Second component','-0.76','1.368','1.271')],[192,108,99,U-399])
heading('The data boundary')
p('<b>Prepare.</b> Use only the complex Fourier transform of f in log position to compute ordered current moments. The transform was checked against independent integration at ten frequencies. Save the 64 by 64 vacuum matrix and 64 means at each of 401 cuts.')
p('<b>Read.</b> Run the receiver with that data file alone in a directory without the pulse generator. Evaluate one Gaussian relative entropy per cut. The cuts are positive, a = exp(t) for t from −5 to 5 in steps of 0.025. No endpoint derivative is included.')
p('<b>Score.</b> Compare the 399 interior predictions with the direct squared derivative. The density implementation was checked by complex-step differentiation. Weight each sample by half the gap between its adjacent cuts.')
equation(r'\mathrm{error}=\frac{\sum_i h_i|\widehat{\mathcal{E}}_i-\mathcal{E}(a_i)|}{\sum_i h_i\mathcal{E}(a_i)},\qquad h_i=(a_{i+1}-a_{i-1})/2.',17)
note('What was supplied','The chosen modular-frequency transport, the mapping to real cuts and the coherent source family are inputs. This protocol tests recovery of an unknown profile conditional on those choices. It does not show that arithmetic comparison selects them uniquely.')
end([('Protocol',file('PROTOCOL.md')),('Source',file('pulses.py')),('Prepare',file('prepare.py')),('Read',file('readout.py')),('Transport',em(10))])


begin(3,'Method   /   From rational arrows to a measurement','Obtain ordered correlations','Write k = log q divided by 2π. In the selected limit a normalized q arrow contributes a forward weight and its adjoint a weight smaller by 1/q. Their order matters.')
p('For the log profile of any real current smear define the transform below. Inverting the marked one-particle transform on the current vector gives a common multiplier. Its phase cancels from every ordered pair.')
equation(r'F(k)=\int_{\mathbb{R}} f(e^t)e^{ikt}dt,\qquad |M(k)|^2=\frac{e^{\pi k}|\Gamma(1-ik)|^2}{2\pi}=\frac{k}{1-e^{-2\pi k}}.',16.2)
p('This follows by integrating the current vector ip times the Fourier transform of f against p to the power −ik with measure dp/p. An exponential regulator gives the gamma integral. The final identity follows by reflection. With log-cell measure w in k units and unshifted probe transform G, form')
equation(r'C(F,G)=\sum_q\frac{w_q k_q}{1-q^{-1}}\left(\overline{F_q}G_q+q^{-1}F_q\overline{G_q}\right).',18.2)
p('This is the normalized arrow covariance with weights chosen for the grid on page 5. At finite grid we evaluate its Gaussian fluctuation limit. The vacuum matrix has entries C(G<sub>i</sub>,G<sub>j</sub>). The coherent mean follows from the Weyl product, with the pulse ordered first.')
equation(r'm_j(a)=2\,\mathrm{Im}\, C(F,e^{ik\log a}G_j).',18.3)
heading('The 64 real probes')
p('Put y = ln(v/a). Each smear vanishes for y ≤ 0. On the positive ray use associated Laguerre polynomials with decay parameter 2. The transform before translating the probe is')
equation(r'g_j(y)=\frac{ye^{-2y} L_j^{(1)}(4y)}{j+1},\qquad G_j(k)=\frac{1}{(2-ik)^2}\left(\frac{-2-ik}{2-ik}\right)^j.',17.1)
p('Integrating the generating function gives this expression. Each probe vanishes linearly at the cut and has a decaying tail, so smooth compact probes inside the half-line approximate it in the first Sobolev norm. The phase in the mean translates the log profile and cancels in the vacuum matrix.')
note('Locality qualification','Half-line support refers to the continuum functions. A finite set of modular frequencies does not establish exact spatial localization or exact nesting of the measured subalgebras.',True)
end([('Ordered covariance',em(6)),('Weyl limit',em(7)),('Spatial current',em(12)),('Mellin convention',trace(8))])


begin(4,'Method   /   Relative entropy in nats','Infer entropy before differentiating','Compute relative entropy between two displaced Gaussian states with equal covariance on the finite probe algebra. The reader needs no stress tensor or spatial energy integral.')
p('Write C for the ordered vacuum matrix. The fields have commutator 2i times S where S = Im C. Add independent classical displacement noise with covariance ε Re C to each state, ε = 10<super>−9</super>. This fixes a real covariance V and regularizes almost pure modes.')
equation(r'V=(1+\epsilon)\,\mathrm{Re}\,C,\qquad RVR^{\rm T}=1,\qquad iRSR^{\rm T}=U\,\mathrm{diag}(\nu_j)U^*.',16.5)
p('Take R as the inverse Cholesky factor. After real orthogonal reduction a two-dimensional block has unit variances and commutator 2is up to orientation, s = |ν|. Its thermal population ratio is (1−s)/(1+s). A mean vector b in this pair displaces the oscillator by squared amplitude |b|²/(4s).')
p('Displacement preserves entropy. The increase in mean occupation multiplied by minus the logarithm of the population ratio therefore equals the relative entropy. Sum the blocks and use the commuting Gaussian value at zero.')
equation(r'\widehat D(a)=\frac{1}{2}\sum_j\frac{\mathrm{atanh}|\nu_j|}{|\nu_j|}\, |(U^* Rm(a))_j|^2.',20)
heading('The independent continuum target')
p('For a coherent current on the full right half-line the established formula is')
equation(r'D(a)=2\pi\int_a^\infty (v-a)\mathcal{E}(v)\,dv,\qquad D^{\prime\prime}(a)=2\pi\mathcal{E}(a).',17.5)
p('Only the second identity sets the readout normalization. Evaluate adjacent slopes of the measured entropies in a, then take their divided difference.')
equation(r'b_i=\frac{\widehat D(a_{i+1})-\widehat D(a_i)}{a_{i+1}-a_i},\qquad \widehat{\mathcal{E}}_i=\frac{b_i-b_{i-1}}{\pi(a_{i+1}-a_{i-1})}.',17.8)
note('Checks on this step','The oscillator formula agrees with four single-ratio examples. Applying the same stencil to the continuum entropy gives 0.0265% density error. The actual entropy estimates differ from the continuum values by at most 0.01276 nats on the sampled cuts.')
end([('Current entropy',mod(3)),('CCR theory',ccr),('Gaussian reduction',gauss),('Reader',file('receiver.py'))])


begin(5,'Arithmetic   /   Which ratios were used?','The price of a wide frequency range','The earlier primitive-height rule and the present numerical integration rule use the same modular frequencies. They distribute measurement weight differently.')
p('The full rule takes every reduced ratio q = r/d above one with r ≤ L and assigns weight q/(2πm), where m counts the labels. At L = 4,096 there are 5,100,019 labels, yet k reaches only 1.324. There is an analytic obstruction to resolving the chosen family of probes with this band.')
heading('Why the original grid is poorly conditioned here')
p('Write G<sub>j</sub>/G<sub>0</sub> = z<super>j</super>, where z = (−2−ik)/(2−ik). Use the coefficients of (1+z)<super>63</super> as a real test vector. Its squared Euclidean norm is the central binomial coefficient below. Divide the first diagonal entry of the real covariance by the Rayleigh quotient of this vector.')
equation(r'\mathrm{cond}_2(V)\ \geq\ \frac{\binom{126}{63}}{[2\sin(\arctan(k_{\max}/2))]^{126}}>2.35\times10^{31}.',17.3)
p('Indeed |1+z| is bounded by the bracket on this band. This limitation concerns the 64 fixed probes. Other bases and other estimators may behave differently.')
heading('An explicit alternative sampling design')
equation(r'q_{jr}=2^j\left(1+\frac{2r+1}{2B}\right),\quad w_{jr}=\frac{1}{2\pi}\log\frac{B+r+1}{B+r},\quad 0\leq r<B,\quad 0\leq j<J.',15.5)
p('Use B = 8 and J = 2,048. The midpoint of each ratio cell is rational and w is its exact width in k. In the marked observable use amplitude √(w/μ<sub>q</sub>), where μ<sub>q</sub> is the source probability. For fixed J this is ordinary quadrature as B grows. At fixed probe count the upper tail of the covariance integral decreases as the inverse square of the bandwidth, since G decays as k<super>−2</super>.')
p('For N = floor(q) the real source starts at x ≤ 1/q. In shell m write L<sub>m</sub> for the least common multiple through m and Z for the arithmetic normalization. Every row-m binomial coefficient divides L<sub>m</sub>, since each prime power up to m contributes at most one to the valuation. Thus L<sub>m</sub> ≥ 2<super>m</super>/(m+1).')
equation(r'\mu_q\leq\frac{1}{Z}\sum_{m\geq N}\frac{\log(1+1/m)}{L_m}\leq\frac{2^{2-N}}{Z}.',17)
note('The operational gap','The highest octave uses N at least 2<super>2047</super>. The covariance calculation cancels the tiny source mass algebraically. The number of retained ratios alone cannot establish a practical preparation cost.',True)
end([('Label measure',em(5)),('Normalized probes',em(6)),('Original grid',bound(7)),('Shells',em(4)),('Band test',file('controls.py'))])


begin(6,'Robustness   /   Twenty secondary runs','Which changes break the test?','Vary one setting at a time around the committed primary experiment. Errors include negative density values. Neither the pulse nor the grid is shifted to improve agreement.')
rows=data('sensitivity')
def err(r):
    return 'Unresolved' if r['relative_L1']=='ill-conditioned' else f"{100*float(r['relative_L1']):.3f}%"
def setting(name,field):
    return [(r[field],err(r)) for r in rows if r['variation']==name]
left=setting('octaves','octaves')
right=setting('bins','bins')+setting('probes','probes')[:2]
table([('Octaves J','Error','Other variation','Error')]+
      [(s,e,v+(' bin' if i==0 else ' bins' if i<4 else ' probes'),f) for i,((s,e),(v,f)) in enumerate(zip(left,right))],
      [95,128,152,U-375],right=[1,3],row=22)
p('At 64 octaves the condition number exceeded the diagnostic limit of 10<super>10</super>, so the sweep omits that inverse. With 128 octaves the inverse exists but the profile fails the target. Even at full bandwidth, one bin per octave loses most of the useful signal.')
heading('Why more bandwidth can give a larger error')
p('The primary grid scored 0.383%. The smaller 1,024-octave grid scored 0.311%. At fixed probe count the receiver approximates the full half-line algebra. The quadrature, finite probe family and numerical derivative have separate errors. Their sum need not decrease monotonically.')
table([('Variation','Setting and error','Setting and error','Setting and error'),
       ('Probes','32     1.083%','48     0.645%','64     0.383%'),
       ('Added covariance','10⁻⁵     2.462%','10⁻⁷     0.341%','10⁻¹¹     0.383%'),
       ('Step in ln a','0.1     0.585%','0.05     0.376%','0.0125     0.391%')],
      [138,119,119,U-376],row=22)
note('A failed individual measurement','At a = 1 the first probe mean agrees with the spatial commutator to within 5.4 × 10<super>−7</super>. For probe 63 the spatial result is effectively zero but the primary grid gives 0.002478. Increasing to 128 bins reduces this discrepancy below 0.000010. Success on the aggregate profile cannot certify every ordered correlation.',True)
end([('All runs',file('sensitivity.csv')),('Individual means',file('means.csv')),('Spatial commutator',em(13)),('Audit',file('audit.py'))])


begin(7,'Control   /   Same energy, different information','Forget the sign of the pulse','Prepare either coherent sign with equal probability, then discard its label. Both branches have the same current energy density. The resulting mixture is generally non-Gaussian.')
p('Averaging the means gives zero. Substituting that mean into the Gaussian receiver would discard all changes of even moments and give a spurious zero entropy. We instead compute the two displaced density matrices and mix them before evaluating relative entropy.')
heading('One independently checkable mode')
p('Keep the first two probes at cut a = 1. After whitening, s = 0.755876 and the thermal ratio is 0.139033. Write σ for this oscillator state, W for a displacement and λ for the pulse amplitude. The displacement z at λ = 1 has squared modulus 3.004681.')
equation(r'\rho_\pm=W(\pm\lambda z)\sigma W(\pm\lambda z)^*,\qquad \rho_{\rm mix}=(\rho_++\rho_-)/2.',16.7)
p('At Fock cutoffs 40 and 72, compute the relative entropy of each state against σ by diagonalizing its density matrix through a singular value decomposition. The branch result agrees with page 4. The two cutoff answers agree at the precision shown.')
rows=[r for r in data('sign_control') if r['levels']=='72']
table([('Amplitude','Excess occupation','Branch D','Mixture D')]+
      [(r['amplitude'],*(f"{float(r[k]):.6g}" for k in ('excess_mix','D_plus','D_mix'))) for r in rows],
      [98,150,123,U-371],row=21.5)
p('Halving λ from 0.01 to 0.005 reduces the excess occupation and each branch entropy by exactly a factor of four in the continuum oscillator. The computed mixture entropy falls by a factor of 15.989. For the same amplitude, mixing preserves occupation.')
note('What this tests','One mode exhibits the expected fourth-order suppression at weak amplitude. For the entire half-line the existing result gives a mixture term smaller than quadratic at each fixed cut. The one-mode calculation supplies no uniform fourth-order estimate for the field.')
end([('Branch identity',mod(4)),('Continuum proof',mod(5)),('Finite oscillator',file('sign_control.py')),('Table',file('sign_control.csv'))])


begin(8,'Verification   /   Independent calculations','What has passed, and what remains?','We tested a receiver in an existing continuous representation. The result depends on the marked log-ratio observations and on the calibrated family of half-line probes.')
heading('Two known interval answers')
p('For the interval (0,1) use the log odds t = ln(v/(1−v)). Compare the spatial modular integral against the spectral calculation from the Fourier transform H of the transformed pulse. These are interval values, distinct from the right half-line values differentiated in the holdout.')
equation(r'2\pi\int_0^1 v(1-v)\mathcal{E}(v)\,dv=2\pi\int_0^\infty k^2|H(k)|^2\,dk.',17)
p('The spectral values use 128 octaves and 128 bins in each octave. Evaluate H independently with Gauss-Legendre integration in log odds. All values are in nats.')
table([('Profile','Analytic target','Spectral result','Absolute error'),
       ('Polynomial','π / 3','1.0471975486','2.64 × 10⁻⁹'),
       ('Sine','π / 3 + 133 / (144π)','1.3411920980','8.06 × 10⁻¹⁰')],
      [104,133,133,U-370],row=23)
p('The original primitive-height rule at 4,096 still gives 0.8101200750 for the polynomial. It covers a much smaller frequency band. These calibrations use the interval modular spectrum directly, separately from the 64-probe holdout.')
heading('Reproduce the blind readout')
p('The folder 01-chiral-current contains the protocol, raw moments, inference code, prediction, independent reference and checks. The reader runs from records.npz, receiver.py and readout.py alone. The source and analytic derivative are needed for regeneration and grading. All calculations use natural logarithms.')
note('Assessment','The sampled moments are sufficient for this held-out coherent profile in the stated error metric. The practical cost of generating them remains open. A useful next experiment would cap the real preparation cost, include finite-sample errors and test a new undisclosed source with the same decoder.')
p('The test does not calibrate a physical length or Newton’s constant. Its sign control illustrates why relative entropy alone is insufficient as a universal measure of deposited energy.')
end([('Interval calculation',bound(5)),('Calibrations',file('calibration.csv')),('Independent reference',file('grading.csv')),('Protocol',reg)])
c.save()
with fitz.open(tmp/'body.pdf') as pdf:
    for pg,rect,data in formulas:
        with fitz.open(stream=data,filetype='pdf') as src:
            pdf[pg].show_pdf_page(rect,src,0)
    pdf.save('chiral-current.pdf',garbage=4,deflate=True,use_objstms=1)
with fitz.open('chiral-current.pdf') as pdf:
    for pg in pdf:
        assert len(pg.get_links())>=3 and '\ufffd' not in pg.get_text()
        assert all(ch[1] for span in pg.get_texttrace() for ch in span['chars']),pg.number+1
scratch.cleanup()
