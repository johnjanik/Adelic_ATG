from pathlib import Path
import csv, tempfile
scratch=tempfile.TemporaryDirectory(prefix='atg-null-writes-')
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
c.setTitle("Writing on two null lines")
c.setAuthor("Adelic ATG · black hole information")
c.setSubject('Arithmetic signals, opposite modular translations and resolution')
M=48; R=W-M; U=R-M
ink='#142D42'; teal='#096B63'; orange='#97411F'; grey='#435E70';line='#C9DAD9';pale='#EDF6F4';faint='#F5F7F9';light='#F9EFE8'
formulas=[]
revision='6d23ecb4a44100013b78298674f4d0f994a04d4a'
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
    text(R,36,'NULL DIRECTIONS    /   %02d  OF  21'%i,'SB',8.1,grey,'right')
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
    text(M,807,'Adelic ATG   /   Writing on two null lines','Sans',8.1,grey)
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

begin(1,'Result   /   Arithmetic matter and the location of a return','Writing on two null lines','Can the same exchange produce a detectable failure of commutation in each of two complementary light directions as the measurements become finer?')
note('What the exchange supplies','Yes, conditionally. At a common stage of the return, the arithmetic writer and reader have noncommuting components on <b>every nonempty proper subset</b> of the three records. Thus every division of whole records between two occupied lines works. No second coupling is needed.')
p('The qualification matters. A record can carry a quantum phase without carrying a particular spacetime coordinate. The same internal experiment fits on one line. Even a second line that participates can have an arbitrarily weak commutator. The present arithmetic data do not force the two-direction conclusion.')
heading('Three different tests')
table([('Test','Result at fixed internal duration','Pages'),
       ('Internal operator histories','All six subsets pass, uniformly in the label cutoff','2–6'),
       ('A sign sent through a reset','One phase law tests all three records','7–9'),
       ('Physical location','Placement is free and confinement costs energy','10–13'),
       ('Reciprocal translations','Vacuum commutators across cuts decay','14–19')],[156,287,U-443],right=[2],row=24)
p('For two unit legs, a local modular rotation to quadrature on any of the three records gives an odd sign contrast above 3.6 × 10<super>−10</super>. This is an absolute lower bound on ideal probabilities. A practical experiment may need far more sensitivity than the word “nonzero” suggests.')
note('What resolution means','Adding rational transitions leaves the bounds intact. Shrinking both interaction times removes the signal. Placing the same operations into smaller physical intervals raises a separate energy problem. Identifying these limits would assume part of the geometry being sought.',True)
p('The application to the Bekenstein bound requires a physical radius and a common energy normalization. Neither follows from a return signal alone.')
end([('Previous localization test',rec(16)),('Return protocol',rec(3)),('Complementary clocks',paired(3)),('Current sectors',em(17))])


begin(2,'Arithmetic setup   /   The unchanged three-record interaction','Three records, one generator','Use the finite arithmetic window, its trace and its distinguished state. Both functionals discard every arrow of degree other than one.')
p('Let L<sub>m</sub> be the least common multiple up to m. The finite coordinates have normalized Haar measure and V, Z normalize the two laws on the window.')
equation(r'0<x\leq 1,\quad y\in L_{\lfloor 1/x\rfloor}\widehat{\mathbb{Z}},\qquad d\tau=\frac{dx\,dy}{V},\qquad d\psi=\frac{dx\,dy}{Zx}.',16)
p('The partial shift w<sub>q</sub> multiplies both coordinates by a positive rational q when both ends lie in the window. Its initial and final projections are P<sub>q</sub> and Q<sub>q</sub> = P<sub>1/q</sub>. Write h<sub>q</sub> = τ(P<sub>q</sub>). For a diagonal projection D under P<sub>q</sub>, the product formula gives')
equation(r'\psi(w_q D w_q^*)=q^{-1}\psi(D),\qquad e^{iuR}w_q e^{-iuR}=q^{-iu}w_q,\qquad R=-\log x.')
heading('Keep the coupling of the return experiment')
equation(r'J_q=w_q\otimes w_q\otimes w_{1/q^2},\qquad G=\sum_{q>1}\lambda_q(J_q+J_q^*),\qquad\lambda_q=h_q^2 h_{q^2}.')
equation(r'K=R_1+R_3+G,\qquad \alpha_t(A)=e^{itK}A e^{-itK}.',16)
p('Here K is the logarithm, up to a constant, of the interacting density for the product trace. The numerical coupling of G is one as in the earlier study. The free evolution gives J<sub>q</sub> the phase q<super>it</super>. This clock is distinct from a vacuum dilation of a half-line.')
heading('Write a sign on the first eligible edge')
p('Fix b = 3/2, ω = log b and w = w<sub>b</sub>. Drop b on P and Q. The two sign channels have the following Kraus operators, with c = 3/5 and d = 4/5.')
equation(r'E=P(1-Q),\qquad T=wE,\quad F=TT^*,\qquad L_\pm=cE\pm dT,\quad 1-E.')
p('The ranges of E and F are orthogonal. Write ψ<sub>±</sub> for the two outputs from ψ. The read effect is 1/2 + C<sub>P</sub>. For D under P set C<sub>D</sub> = (wD + Dw*)/4. In particular C<sub>E</sub> belongs to the algebra generated by the two writing channels’ displayed Kraus operators, by subtraction and taking adjoints.')
note('Preparation data','Use ν on arm two, the output from τ with Kraus operators w and 1 − P. Its density is 1 − P + Q. Use η on arm three, the plus preparation from ψ at b². For a separate calibration, ξ is the plus preparation from τ on arm two at b.')
end([('Window',window(3)),('Modular generator',rec(2)),('Sign channels',rec(3)),('Exchange weights',front(7))])


begin(3,'Criterion   /   Compare the two operations at the same cut','Which commutator would locate a record?','In a product of two line algebras, operators on opposite factors commute. The test is a failure of commutation <i>within each line</i> after taking expectations over the other line.')
equation(r'A=\alpha_{-t}(C_E^{(1)}),\qquad B=\alpha_s(C_P^{(1)}),\qquad t,s>0.',17)
p('Transport the writer forward to the middle in the state evolution convention. Pull the future reader back to the same cut. These are histories on the two sides of the replacement. The replacement itself is irreversible. Pages 7–9 compute what survives it.')
bar(M,y,U,72,faint)
for ix,txt in enumerate(['Writer on 1','Middle cut','Reader on 1']):
    x=M+72+ix*(U-144)/2
    text(x,y+27,txt,'SB',10.2,ink,'center')
    text(x,y+50,['Sign ±','Only 2 persists','Binary effect'][ix],'Sans',9.2,teal,'center')
arrow(M+119,M+201,y+27,orange)
segment(R-119,y+27,R-201,y+27,orange,1.3)
for off in [-3,3]: segment(R-201,y+27,R-197,y+27+off,orange,1.3)
text(M+160,y+50,'duration t','Sans',8.8,orange,'center')
text(R-160,y+50,'duration s','Sans',8.8,orange,'center')
y+=84
p('Keep arms J and evaluate the others in a normal state φ. The resulting operators are called slices. Evaluate their commutator in a state σ on J. Tensor factors below are reordered as needed.')
equation(r'X_J=({\rm id}_J\otimes\varphi)(A),\quad Y_J=({\rm id}_J\otimes\varphi)(B),\quad m_J=i\sigma([X_J,Y_J]).',15.6)
p('If the two original operators are confined to rectangles, the slices belong to their respective projected intervals. Disjoint intervals on a line would give zero by locality. A nonzero mean forces overlap there. A mean above 4ε in magnitude even rules out disjoint contractive approximations within ε in operator norm.')
heading('An operational interpretation with a stated requirement')
p('Since the norms are at most 1/4 and 1/2, each X ± iY is a contraction. Given coherent access, use it as a success Kraus operator. The difference of the success probabilities is exactly 2m.')
note('Limits of the criterion','The raw endpoint operations act on arm one. A noncommuting slice at the cut neither moves an endpoint to another line nor supplies a physical implementation of coherent access. Different subsets may require different calibration runs.',True)
end([('Slice test',rec(16)),('Middle reset',rec(3)),('Causal response',prior(3))])


begin(4,'Uniformity   /   Contributions of other arithmetic paths','Control every rational label','The signal on the transmitted records is small. A bound using only the norm of the interaction can swamp it. Keeping the product of the labels in each term resolves the signal.')
p('Give q and its inverse the same weight l(q) = λ<sub>q</sub> for q &gt; 1, and put l(1) = 0. The following strict bounds also hold when any collection of inverse pairs is removed.')
equation(r'\sum_q l(q)<M=.027,\quad \sum_q l(q)^2<S=7.27\,10^{-5},\quad \sum_q l(q)l(b/q)<L=2.7\,10^{-6}.',14.2)
p('For q = a/d &gt; 1 in lowest terms, the real width is at most d/a and the source must be divisible by d. Thus h<sub>q</sub> ≤ 1/(Va) and λ<sub>q</sub> ≤ 1/(V³a<super>4</super>). Above height N, the omitted mass is at most 1/(V³N²) by integral comparison. Each omitted entry is at most A = 1/[V³(N+1)<super>4</super>].')
table([('Height N','Signed labels','Mass cap','Square cap','Pair cap')]+[(r['height'],r['signed'],f"{float(r['mass_cap']):.7f}",f"{float(r['square_cap']):.6g}",f"{float(r['pair_cap']):.6g}") for r in data('convolution')[-3:]], [83,100,99,106,U-388],row=21)
p('At each height add the mass cap times A to the square sum and twice that amount to the pair sum. All comparisons use rational enclosures before rounding the table. Height 32 suffices.')
heading('Bound the error after a single exchange')
p('In the interaction picture an order n nested commutator expands into at most 2<super>n</super> words per label tuple. Ordered times give |t|<super>n</super>/n!. The unrestricted remainder after degree one in time is bounded, relative to the free operator norm, by H(t) below. For a specified product b or its inverse the corresponding bound per oriented word uses R(t).')
equation(r'H(t)=\frac{(2M|t|)^2}{2(1-2M|t|/3)},\qquad R(t)=2Lt^2+\frac{4SM|t|^3}{3(1-M|t|/2)}.',16.4)
p('Indeed the two-label convolution at any product is at most S by Cauchy–Schwarz. For n ≥ 3 this gives S M<super>n−2</super>. Sum the series using the largest successive ratio in each tail. These bounds apply for |t| ≤ 3. Absolute convergence permits all state slices and the infinite exchange.')
end([('Shell bounds',rec(17)),('Full exchange',front(9)),('Grading',rec(4))])


begin(5,'Proof   /   One exchange on either side of the cut','What arrives on the other arms?','For the three subsets omitting the original writer, take the first arm in ψ. The only possible outgoing labels are fixed by cancellation on this arm.')
p('For q = b, b² write E<sub>q</sub> = P<sub>q</sub>(1 − Q<sub>q</sub>). Set a<sub>1</sub> = cdψ(E), a<sub>2</sub> = cdτ(E), a<sub>3</sub> = cdψ(E<sub>b²</sub>), and d<sub>D</sub> = (1 − 1/b)ψ(D). Use the states of page 2. The columns below specify how each contraction is tested.')
table([('Arms J','Omitted arms','State σ on J','Directed shift Z','Factor a'),
       ('2','ψ on 1, η on 3','ν','w','a₃'),
       ('3','ψ on 1, ξ on 2','ψ','w at 1/b²','a₂'),
       ('2 and 3','ψ on 1','ν tensor ψ','Both shifts','1')],[73,139,105,111,U-428],right=[],row=22)
p('The D w* term on arm one requires the product of inserted labels to be b. The other term requires its inverse. Every word on J is therefore a diagonal multiplier times the corresponding partial shift, restricted to its admissible source. Slicing α<sub>r</sub>(C<sub>D</sub>) gives Z times the following multiplier, plus its adjoint. Here λ = λ<sub>b</sub> and S<sub>r</sub> = sinc(ωr/2), with sinc z = sin(z)/z.')
equation(r'-\frac{i\lambda a d_D}{4}\,r e^{3i\omega r/2} S_r + f_{D,r},\qquad \Vert f_{D,r}\Vert_\infty\leq\frac{a}{4}R(r).',17)
p('For the single insertion, ψ([w,Dw*]) = −d<sub>D</sub>. The free phase of Dw* and the integrated phase of the exchange give the product below. The omitted coherent arm evaluates its shift to a.')
equation(r'e^{i\omega r}\int_0^r e^{i\omega u}\,du=r e^{3i\omega r/2}S_r.')
p('For each higher word only one off-diagonal term of the omitted plus state survives. On an operator of norm one its magnitude is at most cd times the source mass by Cauchy–Schwarz applied to E<sub>q</sub> and w<sub>q</sub>E<sub>q</sub>. This explains the factor a even in the error.')
note('A preparation distinction','Keeping arm three alone uses the extra calibration ξ. With the original diagonal input ν on arm two that slice would vanish. Keeping both 2 and 3 together needs no coherence on an omitted partner.',True)
end([('Writer amplitudes',rec(7)),('Directed paths',rec(4)),('Return reader',rec(5))])


begin(6,'Theorem   /   Every division into two nonempty groups','All six subsets pass the test','For 0 &lt; t,s ≤ 1 the following bounds hold for the full arithmetic generator and for every symmetric cutoff retaining b. Keep the preparations fixed, including the shift at b².')
table([('Kept arms','Sign of m','Lower bound on |m|','Unit legs, |m| above'),
       ('1 or 12 or 13','positive','0.0044 (t + s)','0.009'),
       ('2','negative','3.6 × 10⁻¹¹ ts(t + s)','7.5 × 10⁻¹¹'),
       ('3','negative','2.0 × 10⁻¹¹ ts(t + s)','4.2 × 10⁻¹¹'),
       ('23','negative','Formula below','3.0 × 10⁻⁹')],[111,88,161,U-360],right=[3],row=21)
p('For sets containing arm one, restrict ψ, τ, ψ to the omitted arms for slicing and to the retained arms for evaluation. A diagonal omitted arm kills every single insertion. The free answer is d<sub>E</sub> sin(ω(t+s))/8. Using norms 1/4 and 1/2, the error is at most [H(t)+H(s)+H(t)H(s)]/4. Use H(t) ≤ tH(1) and concavity of sine.')
heading('The sign on a transmitted arm')
p('Put D<sub>J</sub> = σ(Z*Z − ZZ*). On source multipliers g, the functional σ(Z*Zg − ZgZ*) is nonpositive and has norm |D<sub>J</sub>|. Indeed the density 1 − P + Q increases weakly across w and the third density gains a factor b². Integrating gives')
equation(r'D_2=-2\tau(E),\quad D_3=-(1-b^{-2})\psi(P_{b^2}),\quad D_{23}=-[2h_b-(1+b^{-2})\tau(PQ)]\psi(P_{b^2}).',13.5)
p('In the commutator only opposite orientations survive. Apply the functional to twice the imaginary part of the first multiplier times the conjugate of the second, at −t and s. With r(t) = R(t)/(λt), put')
equation(r'e(t,s;u,v)=\frac{r(t)}{u}+\frac{r(s)}{v}+\frac{r(t)r(s)}{uv}.',15.5)
equation(r'\left|\frac{8m_J}{D_J(\lambda a)^2d_Ed_P\,ts}-S_t S_s\sin(3\omega(t+s)/2)\right|\leq e(t,s;d_E,d_P).',16.2)
p('Divide the bracket by t+s. Its leading term is at least (1 − ω²/24)² sin(3ω)/2. Since r(t) ≤ tr(1), d<sub>E</sub> ≤ d<sub>P</sub> and 2ts ≤ t+s, the error after division is at most r(1)/d<sub>E</sub> + r(1)²/(2d<sub>E</sub>d<sub>P</sub>). The enclosed constants on page 20 give the table.')
note('Consequence','Any way of putting whole arms on two occupied lines contains a positive test on the side with arm one and a negative test on the other. This conclusion concerns the specified slices at the middle cut.')
end([('Arithmetic inputs',rec(7)),('Alternative tests',rec(9)),('Two lines',rec(16))])


begin(7,'Probability experiment   /   An unscaled test after replacement','Does the surviving record really matter?','Run the same exchange for time t with inputs ψ±, ν and η. Keep only arm two. Reload arms one and three with ψ and η, run the exchange for time s, then read 1/2 + C<sub>P</sub> on arm one.')
p('Write δ<sub>t</sub> for the difference of the two middle marginals and h<sub>t</sub> for its signed density relative to τ. Pull the centered final reader back to the middle as Y = Y<sub>2</sub>(s) from page 5. With y its forward b component, Y = y + y*.')
equation(r'\delta_t(D)=[(\psi_+-\psi_-)\otimes\nu\otimes\eta](\alpha_t(1\otimes D\otimes 1)).',15.3)
heading('Reverse an optional phase on the middle record')
p('Apply V<sub>θ</sub> = exp(iθE) just before the second leg. Let Δ<sub>θ</sub> denote the final plus probability minus the final minus probability. Since Ey = 0 and yP = y, this response has exactly one harmonic.')
equation(r'\Delta_\theta=\delta_t(V_\theta^*YV_\theta)={\rm Re}\,[Z_P+(e^{i\theta}-1)Z_E],\qquad Z_D=2\delta_t(yD).')
equation(r'\mathcal{O}=\frac{\Delta_{\pi/2}-\Delta_{-\pi/2}}{2}=\Delta^\prime_0=-{\rm Im}\,Z_E=i\tau(E[h_t,Y]).',17)
p('This identity measures a commutator of the actual signed state with the returned effect. A nonzero value rules out commuting state and reader. The phase intervention diagnoses an existing response. The ordinary return uses θ = 0.')
heading('Calculate the signed state on a b transition')
p('For a diagonal source multiplier f, the signed input on arm one selects the inverse orientation. Its amplitude is 2a<sub>1</sub>. Arm three contributes a<sub>3</sub>. The free phase on arm two is trivial. The integral of the inverse exchange phase gives')
equation(r'\delta_t(wf)=2i\lambda a_1a_3\,t e^{-i\omega t/2}S_t\,\nu(Pf-wfw^*)+\epsilon_f,')
equation(r'|\epsilon_f|\leq 2a_1a_3 R(t)\Vert f\Vert_\infty.')
p('The same product restriction as on page 4 controls this remainder. This time it is the b degree of the tested middle observable and the diagonality of ν that force the inverse product.')
note('Eleven transitions suffice at unit duration','Truncate w in the final effect to sources with fewer than eleven consecutive predecessors. The earlier trace-square estimate applies also to all the phase tests here and on page 9, since unitary conjugation preserves that norm. With N = 11 set h = 1/(V b<super>N</super> L<sub>86</sub>) since the integer part of b<super>N</super> is 86. The odd contrast error is at most 2 × 21.087 √(h/8), below 7.28 × 10<super>−19</super>. This threshold counts transitions and leaves the cost of preparing them open.')
end([('Eleven layers',rec(10)),('Reset protocol',rec(3)),('Return probabilities',rec(8)),('Contact test',prior(4))])


begin(8,'Detectability   /   Absolute probabilities and statistics','How large is the observable effect?','Combine the two legs before taking the short-time limit. The return probabilities and the contrast under phase reversal have different leading powers.')
p('Put b<sub>D</sub> = ν(wDw* − D). Direct integration gives b<sub>P</sub> = 2τ(E). The source E has zero ν-weight and its image has density 2 − P. Thus b<sub>E</sub> ≥ 2τ(E) − τ(PQ) &gt; 0.4012. The functional with this difference is positive on source multipliers. Applying pages 5 and 7 gives')
equation(r'\left|\frac{-Z_D}{\lambda^2 a_1 a_3^2 d_P b_D\, ts}-e^{i\omega(3s-t)/2} S_t S_s\right|\leq e(t,s;b_D,d_P).',16.7)
p('For equal legs 0 &lt; t ≤ 1, use cos(ωt) ≥ cos ω, sin(ωt) ≥ t sin ω, and e(t,t) ≤ t e(1,1) with the indicated arguments. This yields two resolution-independent probability bounds at fixed t.')
equation(r'-\Delta_0>8.6\,10^{-10}\,t^2,\qquad \mathcal{O}>3.0\,10^{-10}\,t^3.',18)
table([('Each leg','Ordinary floor','Odd floor','Phase difference floor')]+[(r['duration'],*[f"{float(r[k]):.3g}" for k in ['minus_original','odd_part','two_phase_difference']]) for r in data('return') if r['duration'] in ['0.1','0.5','1','2','3']],[70,149,116,U-335],row=21)
p('Table entries summarize the calculated lower estimates, rounded for display. Times above one are separate point checks. The estimates give quadratic and cubic upper orders too, so a shrinking internal duration washes out both signals.')
heading('A conservative counting experiment')
p('For an odd contrast at least c, estimate each of four probabilities within c/4. Hoeffding’s inequality and a union bound give error at most c/2 with 95% confidence using at least 8 log(160)/c² independent trials per setting, rounded up. At c = 3 × 10<super>−10</super>, about 4.52 × 10<super>20</super> per setting suffice.')
note('How to interpret the count','This sufficient sample size is based on the certified floor. It gives no lower bound on the resources of a better experiment. The result also assumes that the middle phase and the prescribed preparations are available.',True)
end([('Original readout',rec(8)),('Finite precision',rec(10)),('Earlier contrast',prior(8))])


begin(9,'Operational test   /   One return, four clock shifts','All three records carry the same phase','Keep the original inputs and the reset. The following diagnostic needs independent control of a local clock shift. It uses no alternate coherent input on arm two.')
p('Apply the unitary exp(iuR) to any indicated record at its indicated stage. This is the single-record arithmetic modular unitary, even on the middle record where the input ν was prepared from the trace. The shift acts on the state by conjugation. The measured effect therefore sees a degree q multiplied by exp(iu log q).')
table([('Clock shift','Stage','Degree in the term ZP','Weight'),
       ('u₁','Immediately after the sign write','1/b','−1'),
       ('u₂','On the retained record','b','+1'),
       ('u₃','On the first preparation of arm 3','b²','+2'),
       ('v₃','On the reloaded arm 3','1/b²','−2')],[92,202,135,U-429],right=[2,3],row=21)
p('To see these degrees, the forward b term y on arm two comes from an insertion product b in the second leg. This puts 1/b² on the reloaded third arm. The diagonal middle input forces product 1/b in the first leg. The other term is the adjoint. This argument applies to every order and every permitted cutoff.')
equation(r'\Phi=\omega(-u_1+u_2+2u_3-2v_3),\qquad \Delta(\mathbf{u})={\rm Re}(e^{i\Phi}Z_P).',16.4)
equation(r'\frac{\Delta(\mathbf{u})-\Delta(-\mathbf{u})}{2}=(-{\rm Im}\,Z_P)\sin\Phi,\qquad -{\rm Im}\,Z_P>3.6\,10^{-10}t^3.',15.6)
p('The inequality uses page 8 with b<sub>P</sub> in the imaginary part for equal legs 0 &lt; t ≤ 1. A single shift of magnitude one gives an absolute odd part above 1.4 × 10<super>−10</super> t³ in any row. Equal first and middle shifts cancel. Equal shifts on the two third preparations cancel as well.')
heading('What really fails to commute?')
p('At each stage take the reduced state density and effective reader, putting the sign difference in the appropriate one. A nonzero derivative forces their commutator to be nonzero. Indeed replace R by min(R,N). If the two commute the derivative is zero by trace cyclicity. The reader has just the two indicated degrees, so the truncated commutators converge strongly, uniformly bounded by the log step times the sum of the two component norms.')
p('Two-valued controls also suffice. A phase θ on E after the sign or on E<sub>b²</sub> after either plus preparation multiplies the sole relevant coherence by its oriented phase. The three angles enter as −θ, +θ, −θ respectively. On the middle arm use page 7. These tests concern distinct stages. No common physical location is assumed.')
end([('Grade selection',rec(4)),('Local clock',rec(2)),('Arm preparations',rec(3))])


begin(10,'Geometry I   /   Independent current channels','When two directions really are present','The arithmetic construction supplies independent currents from disjoint marked residue cells. A choice of two coordinates makes them into a product net on a longitudinal spacetime.')
equation(r'\mathcal{D}(I,J)=\mathcal{A}_u(I)\,\overline{\otimes}\,\mathcal{B}_v(J),\qquad u=T+X,\quad v=T-X.',17)
p('Use the right half-line in u and the left half-line in v. The wedge vacuum acts by opposite dilations. The individual translations are positive. Local commutation on each line is enough for the overlap argument, independently of how the wedge is interpreted physically.')
heading('A sufficient realization')
p('Each interval can contain an arithmetic factor with vacuum restriction ψ or τ. The earlier construction uses a thermal oscillator and an independent continuous label, with the finite factor represented by left multiplication. Use disjoint copies for whole records. A faithful normal embedding preserves all products and norms. Normal tests on the image extend to normal states of the ambient algebra.')
table([('u carries','v carries','u test, |m| above','v test, |m| above'),
       ('1','2 and 3','0.009','3.0 × 10⁻⁹'),
       ('1 and 2','3','0.009','4.2 × 10⁻¹¹'),
       ('1 and 3','2','0.009','7.5 × 10⁻¹¹'),
       ('1, 2 and 3','No record','Use full algebra','Exactly zero')],[102,107,146,U-355],right=[2,3],row=23)
p('The first three rows use unit legs. They also work with the two coordinates exchanged. If an interval bound is already given for each history, the distances between its write and read centers on each axis are at most the sums of the respective half-widths. Affine rescaling preserves these internal tests.')
note('A missing implication','The fourth placement uses exactly the same writer, generator, reset and reader. All second-line slices are scalar. Permitting a second vacuum inclusion does not require the records to use it. The interaction alone therefore cannot force the first three rows.',True)
p('For every row, an embedding into a local algebra is an existence statement. Generating the embedded operations with available physical controls is a further dynamical problem.')
end([('Residue cells',em(17)),('Embedding',detect(20)),('Oscillators',detect(8)),('Two coordinates',rec(16))])


begin(11,'Nonuniqueness   /   Histories under the shared boost','What can a common dilation distinguish?','Even adding all vacuum correlations under the common wedge modular flow can leave the assignment of currents to the two lines undetermined.')
p('Use identical current copies for the second record on u and a spare channel on v. Include a spare copy for each component of its oscillator and classical label realization. Place the active apparatus in a bounded interval strictly inside the positive u half-line.')
heading('An explicit interchange of chiral channels')
p('On real current smears away from zero use the increasing projective map j(x) = −1/x. It interchanges the two half-lines. The following quadratic and antisymmetric forms, up to fixed factors, determine the one-particle inner product.')
equation(r'\int_{\mathbb{R}^2}\frac{|f(x)-f(y)|^2}{(x-y)^2}\,dx\,dy,\qquad \int_{\mathbb{R}} f(x)g^\prime(x)\,dx.',16.2)
p('Both are invariant. In the first, the two Jacobians cancel the change of the denominator. In the second, one derivative cancels the substitution. Thus sending f to its composition with j extends by complex linearity and density to a unitary. The complex span on either open half-line is dense by positive-frequency uniqueness. Applying j twice gives the inverse.')
equation(r'j(e^s x)=e^{-s}j(x).',19)
p('Lift the interchange with j in both directions to the symmetric Fock spaces. It fixes the vacuum, sends the product wedge to itself and intertwines its common boost. Compact interval supports map to compact interval supports away from zero. The transported apparatus now has record two on the other line.')
heading('What stays fixed under this operation?')
p('Conjugate all logical preparations, instruments and comparisons together. Every vacuum expectation of products at arbitrary common boost parameters agrees, including those with the transported arithmetic interaction inserted. Yet one placement has only first-line slices and the other has the split 13 | 2.')
note('What would detect the change','Independently anchored translations would see the difference. Inversion conjugates a translation into a different projective motion. This argument fixes the origin wedge and its clock and does not claim invariance under all named displaced cuts.',True)
end([('Current normalization',em(11)),('Half-line generation',cut(11)),('Histories',rec(11)),('Opposite clocks',paired(3))])


begin(12,'Nonuniqueness   /   Both lines participate','A second line can be arbitrarily weak','The failure is quantitative. A second line may carry part of the operations at every resolution while its largest available commutator tends to zero.')
p('Start with the three records on u and a tracial Pauli pair Z, X on v. Split E into E<sub>0</sub>, E<sub>1</sub> by the first nonzero 3-adic unit digit. The source conditions depend on valuations, so the halves have equal ψ-mass. Put F<sub>j</sub> = wE<sub>j</sub>w*. Use the following controlled unitary and logical embedding.')
equation(r'Z_\theta=\cos\theta\, Z+\sin\theta\, X,\quad U_\theta=(1-F)\otimes 1+F_0\otimes Z+F_1\otimes Z_\theta.')
equation(r'\iota_\theta(A)=U_\theta(A\otimes 1)U_\theta^*,\qquad 0\leq\theta\leq 1.',17)
p('The unitary preserves the product reference density since the controls are diagonal and the extra pair is tracial. Transport all logical operations through this same embedding. The entire internal experiment, including its modular dynamics and probabilities, is unchanged.')
heading('Upper and lower bounds on the second line')
p('At zero angle the writer still acts on v, but every slice on v lies in the abelian algebra generated by Z. Since the norm change of U is at most θ, any unit-ball slice changes by at most 2θ. Every pair of such v slices therefore has commutator norm at most 8θ.')
p('For a lower bound at unit legs take the two u slices with τ and ψ on arms two and three. On arm one use a plus preparation restricted to E<sub>0</sub> for the earlier operator and E<sub>1</sub> for the later one, keeping the complementary branch. Only degrees b and 1/b remain after the two diagonal slices. Only the chosen edge contributes to the plus state.')
equation(r'X_v=k_0Z,\quad Y_v=k_1Z_\theta,\qquad k_j\geq a_1\cos\omega/4-H(1)/2>.035.')
p('Thus a Pauli eigenstate detects a magnitude above 0.00245 sin θ for positive angle. On u use the Z-positive v state. The free edges have factors 1 and cos θ. The mean is d<sub>E</sub> sin(2ω)(1 + cos²θ)/16 up to the error on page 6, hence exceeds 0.004.')
note('Refinement','Taking θ to zero along the resolutions removes any uniform second-line floor. This varies the embedding with resolution. A single fixed abelian choice at zero already defeats necessity.',True)
end([('Arithmetic sign',origin(3)),('Placement freedom',rec(12)),('Vacuum preparation',detect(20))])


begin(13,'Cost   /   Positive translation energy','What does spatial refinement cost?','An algebraic embedding can be compressed by dilation. A fixed contrast on a shrinking interval requires a corresponding change in energy or in the state used to test it.')
p('On either chiral line let P generate positive translations and Ω be the invariant vacuum. For a vector ζ write Q(ζ) = ‖P<super>1/2</super>ζ‖², allowing infinity. Let X, Y be bounded self-adjoint operators in one interval of width ℓ. Translate Y by ℓ to a commuting interval, taking a limit from larger displacements if necessary.')
equation(r'|\langle\Omega,[X,Y]\Omega\rangle|\leq 2\ell\sqrt{Q(X\Omega)Q(Y\Omega)}.',18)
p('Indeed the expectation is twice the imaginary part of the inner product of XΩ and YΩ. The translated inner product is real. Subtract and use |1 − exp(iℓp)| ≤ ℓp and spectral Cauchy–Schwarz.')
heading('What if the test state itself carries energy?')
p('For a unit vector χ, replacing the translated operator applied to χ by the translated vector Yχ also changes the input vector by a translation. Its norm difference is at most the square root of 2ℓQ(χ) by the spectral theorem. Thus')
equation(r'|\langle\chi,[X,Y]\chi\rangle|\leq 2\ell\sqrt{Q(X\chi)Q(Y\chi)}+2\Vert X\Vert\Vert Y\Vert\sqrt{2\ell Q(\chi)}.',15.4)
p('The same proof works with an inert purifying system. This accounts for the distinction between a vacuum test and the biased test on the second arithmetic arm. If all three energies stay bounded as ℓ tends to zero, the mean must vanish.')
heading('A bound for the actual arithmetic preparation')
p('In the original single-current realization with vacuum restriction ψ, the preceding study bounded the mean positive translation energy of the two signs averaged over all Kraus branches. With e = ψ(E) its result was')
equation(r'\ell\,\overline{\mathcal{E}}_+\geq\frac{4d^2 e}{3}\sqrt{\frac{\pi}{1+1/b}}>.38507.',17)
p('This estimate uses the original local sign Kraus operators. It does not give the energy of an arbitrary instrument realizing the same statistics. None of these positive generators has yet been identified with energy in joules or with ATG tensor height.')
end([('Energy proof',rec(15)),('Shrinking a history',rec(14)),('Positive momentum',em(12))])


begin(14,'Geometry II   /   Reciprocal translations of one field','Could a single field force the link?','In the second construction both null generators act on the same one-particle space. There are no independent line factors to slice. Test the two interval algebras defined by the wedge itself.')
p('Use H<sub>1</sub> = L²(dp/p) for p &gt; 0, the right half-line real subspace H and its Weyl algebra M in symmetric Fock space. Fix κ &gt; 0. The reciprocal involution L exchanges H with its symplectic complement. Write T<sub>±</sub> for the unitary groups of the displayed generators.')
equation(r'L\xi(p)=\xi(\kappa/p),\qquad P_+=d\Gamma(p),\qquad P_-=d\Gamma(\kappa/p).',16.7)
p('The reciprocal rule applies before summing over particles. Use a and c for the two positive widths in this part of the study. The two relative commutants at the common corner are')
equation(r'\mathcal{B}_+(a)=M\cap (T_+(a) M T_+(a)^*)^\prime,\qquad \mathcal{B}_-(c)=M\cap (T_-(-c) M T_-(-c)^*)^\prime.',14.2)
heading('Their common algebra is scalar')
p('The first interval consists of current smears on (0,a). The second is the Fock reflection by L of the current on (−c,0). A vector in both real spaces has entire momentum extensions F and G before and after reflection, by compact distributional support. On the positive axis F(p) = G(κ/p). Analytic continuation gives the identity off zero. F is bounded at infinity and hence constant. Square integrability for dp/p forces zero.')
p('By Weyl commutant duality the intersection is scalar. More explicitly a common operator commutes with the Weyls for the two symplectic complements. Their real sum is dense because its symplectic complement is zero. All Weyls together act irreducibly.')
heading('Why compact support applies to the full real spaces')
p('Extend a wave by Hermitian reflection in momentum. Pairing symplectically against ip times the Fourier transform of any real exterior test gives the distributional support test, up to normalization. Orthogonality on both exterior rays forces support in the closed interval. The resulting entire function vanishes at zero. Dividing by ip gives a compactly supported real primitive in Sobolev order 1/2. Contracting the support slightly and mollifying gives interior smooth smears in the current norm.')
note('Scope','The intersection of these two edge algebras differs from the larger double-cone algebra obtained by moving both cuts in a single inclusion. The latter can contain many operators.',True)
end([('Reciprocal choice',paired(3)),('Double cone',paired(4)),('Current spaces',cut(11)),('Weyl duality',em(8))])


begin(15,'Reciprocal field   /   The small parameter','Compute the coupling of the two edges','The symplectic interaction is of order κac. Its real covariance includes a logarithm. Both estimates are needed to control arbitrary bounded observables.')
p('For real test functions supported inside the two positive width intervals, use the following current waves, with the negative sign in the second exponent accounting for reflection of the position interval.')
equation(r'\xi_f(p)=ip\int_0^a e^{ipx}f(x)\,dx,\qquad \eta_g(p)=\frac{i\kappa}{p}\int_0^c e^{-i\kappa y/p}g(y)\,dy.',16.4)
equation(r'\langle\xi_f,\eta_g\rangle=\kappa\int_0^a\int_0^c f(x)g(y)\,K(\kappa xy)\,dy\,dx,\qquad r=\kappa ac.')
p('Insert exp[−ε(p + κ/p)] into the momentum integral. The integral for the modified Bessel function gives twice K<sub>0</sub> at 2 times the square root of κ(ε+ix)(ε+iy). Take the boundary from ε positive. With H<sub>n</sub> the harmonic numbers and γ Euler’s constant,')
equation(r'K(z)=2K_0(2i\sqrt{z})=\sum_{n=0}^\infty\frac{(-z)^n}{(n!)^2}\,[2H_n-2\gamma-\log z-i\pi].',16)
p('For smooth interior supports the limit is uniform on the supports. The imaginary part is −πJ<sub>0</sub>(2√z). The following bounds extend the formula by density.')
heading('Decompose the kernel into products of bounded functionals')
p('Positive-frequency Parseval gives π‖f‖² in unweighted momentum. Up to π/(2a), at most half can occur since the Fourier supremum is at most √a‖f‖. Hence ‖f‖ ≤ 2√a‖ξ<sub>f</sub>‖/π. The normalized moments a<super>−1</super>∫(x/a)<super>n</super> f have norm at most 2/π. Inserting log(x/a) multiplies this bound by √2. The same applies to g.')
p('Separate log(κxy) into three logs. Normalize each real moment functional to norm at most one. For the resulting product expansion the sums of absolute coefficients and of absolute imaginary parts are bounded respectively by')
equation(r'\rho=\frac{4r e^r}{\pi^2}(|\log r|+8+2r),\qquad \sigma=\frac{4r e^r}{\pi}.',16.6)
p('Here H<sub>n</sub> ≤ n and 2γ + π + 2√2 &lt; 8. For finitely many independent channels add the bounds, using the appropriate value of κ in each.')
end([('Smears',em(12)),('Bessel integral','https://dlmf.nist.gov/10.32#E10'),('Series','https://dlmf.nist.gov/10.31#E2'),('Reciprocal clock',paired(3))])


begin(16,'Reciprocal field   /   Bounds for arbitrary contractions','Pass from waves to bounded operators','A small symplectic form on unit waves cannot by itself control the operator norm of a Weyl commutator. A vacuum expectation allows a stronger estimate.')
p('Write ω<sub>0</sub>(W(f)) = exp(−‖f‖²/2) with f now a one-particle vector. For a finite sum X of Weyl operators and real linear functionals of norm at most one on its real space, define')
equation(r'X=\sum_f x_f W(f),\qquad M_n(X)=\sum_f x_f e^{-\Vert f\Vert^2/2}\prod_{j=1}^n\ell_j(f).',16)
note('Moment estimate','For n ≥ 1 the magnitude of this moment is bounded by (ne)<super>n/2</super>‖X‖. For n = 1 the sharper bound ‖X‖ holds. Here e is the base of the natural logarithm.')
heading('Proof by a symmetric vacuum matrix element')
p('Represent each functional as the real part of the inner product with a vector h<sub>j</sub> of norm at most one. For real parameters z<sub>j</sub> form h = Σ z<sub>j</sub> h<sub>j</sub>. Two equal Weyl factors cancel their relative phases and give the generating function')
equation(r'F(z)=e^{\Vert h\Vert^2/2}\,\omega_0(W(h/2)XW(h/2))=\sum_f x_f e^{-\Vert f\Vert^2/2-\sum_j z_j\ell_j(f)}.',15)
p('For complex z write u and v for the combinations of h<sub>j</sub> with real and imaginary coefficients. The continued expression uses unnormalized exponential vectors at −i(u−iv)/2 and i(u+iv)/2 in the bra and ket. The remaining scalar has modulus exp[(‖u‖²−‖v‖²)/4]. The product of the two vector norms is exp[(‖u‖²+‖v‖²)/4]. Thus')
equation(r'|F(z)|\leq e^{\Vert u\Vert^2/2}\Vert X\Vert,\qquad |\partial_1\cdots\partial_n F(0)|=|M_n(X)|.',16)
p('Apply Cauchy’s formula on circles of radius 1/√n in each coordinate. There ‖u‖ ≤ √n. This proves the estimate. For n = 1, differentiate the original matrix element at zero. The scalar has zero derivative and each differentiated vacuum vector has norm at most 1/2.')
p('The bound is independent of how many Weyl terms describe X. This uniformity permits passage to a von Neumann algebra on the next page.')
end([('Fock convention',em(8)),('Weyl spaces',em(7)),('Current norm',cut(11))])


begin(17,'Reciprocal field   /   A uniform vanishing theorem','Vacuum commutators vanish with area','Keep a fixed finite collection of reciprocal channels. Let X and Y be arbitrary contractions from the two edge algebras. They can vary at each resolution.')
note('Bound for the two edge algebras','Use ρ and σ from page 15, summed over the channels. For e²ρ &lt; 1 the following estimate holds. The trivial bound 2 is always available.')
equation(r'|\omega_0([X,Y])|\leq 2\sigma\left[1+e^2\left((1-e^2\rho)^{-2}-1\right)\right].',18)
p('For one fixed κ this is O(κac) as ac tends to zero. Here area refers to the product of two coordinate widths. No horizon area is being assigned.')
heading('Proof')
p('For Weyl sums expand the ordered vacuum product. Each pair has its two individual Gaussian factors times the exponential of minus the inner product. The reversed product uses the conjugate inner product. In the difference of the nth powers, telescope one factor at a time. The product expansion on page 15 then has total coefficient magnitude bounded by 2nσρ<super>n−1</super>.')
p('Apply the two moment estimates to the separated terms. Order one costs at most 2σ. For orders n ≥ 2 use n! ≥ (n/e)<super>n</super>. Their total cost is bounded by')
equation(r'2\sigma \sum_{n\geq 2}n\rho^{n-1}\frac{(ne)^n}{n!}\leq 2\sigma e^2\sum_{n\geq 2}n(e^2\rho)^{n-1}.',16.4)
p('Summing yields the display. Norm approximation, then bounded strong approximation by Kaplansky density, extends the estimate to the full two unit balls.')
heading('Every fixed normal state also gives a vanishing mean')
p('Conjugating by a Weyl displacement preserves each interval algebra, so the bound holds in every coherent state. The linear span of these vector states is norm dense in the predual. Indeed an operator annihilated by all of them has zero diagonal exponential-vector matrix elements. Expanding in finitely many complex parameters and their conjugates kills every finite-particle matrix element by polarization.')
p('Approximate a fixed normal state in norm and use the bound 2 on commutator norms. This proves uniform convergence over X and Y for that state, without a universal rate for all normal states. Varying the prepared state with resolution can evade the argument.')
end([('Weyl representation',em(8)),('Local algebras',cut(11)),('Two cuts',paired(4))])


begin(18,'Reciprocal field   /   Actual changes of probability','Energy for a signal across the two edges','A commutator in a fixed state and an output probability after a local preparation are distinct. Work on one channel and start the field in the vacuum.')
p('For either sign allow a deterministic operation with any Kraus operators A<sub>j</sub> in the plus interval, Σ A<sub>j</sub>*A<sub>j</sub> = 1. Write E for the mean of P<sub>+</sub> in its output and E<sub>av</sub> for the average over the two signs. Read the effect (1 + Im W(η<sub>g</sub>))/2 on the opposite edge. Call the absolute probability difference C.')
equation(r'C\leq 2\sqrt{8/\pi}\, r\,\Vert\eta_g\Vert\left(1+\sqrt{a E_{\rm av}}\right).',18)
heading('Replace the opposite wave by its local part')
p('For x in (0,a) define h(0) = 0 and prescribe the derivative below. Bring h linearly back to zero on (a,2a) and extend by zero outside. The current symplectic form and page 15 give')
equation(r'h^\prime(x)=-\kappa\int_0^c J_0(2\sqrt{\kappa xy})g(y)\,dy,\qquad {\rm Im}\langle\xi_f,\xi_h\rangle=\pi\int f h^\prime={\rm Im}\langle\xi_f,\eta_g\rangle.',14.6)
p('Thus W(η<sub>g</sub> − ξ<sub>h</sub>) commutes with every Kraus operator. Its output mean equals its vacuum mean. Since |J<sub>0</sub>| ≤ 1, the slope is at most 2κc‖η<sub>g</sub>‖/π in magnitude. From ‖ξ<sub>h</sub>‖² ≤ π‖h‖‖h′‖ and ‖p<super>−1/2</super>ξ<sub>h</sub>‖² = π‖h‖², the two norms are bounded by D and √a D respectively, where D = √(8/π) r‖η<sub>g</sub>‖.')
heading('Control the local part on the prepared state')
p('For a vector ζ of finite energy the field generator estimate gives')
equation(r'\Vert(W(\xi_h)-1)\zeta\Vert\leq 2\Vert p^{-1/2}\xi_h\Vert\,\Vert P_+^{1/2}\zeta\Vert+\Vert\xi_h\Vert\,\Vert\zeta\Vert.',15.8)
p('This follows by spectral calculus and the annihilation bound from Cauchy–Schwarz in momentum, with the creation term bounded using the canonical commutator. Factor the reader into the commuting remainder and W(ξ<sub>h</sub>) up to a common phase. Apply the estimate to the column of A<sub>j</sub>Ω. Each mean changes from the same remainder by at most D(1 + 2√(aE)). Taking the half-difference yields the displayed conservative bound.')
p('Consequently fixed positive contrast for bounded wave norms requires energy of order at least 1/(ar²) as r decreases. This assumes no coherent form for the writer.')
end([('Field convention',em(7)),('Positive energy',rec(15)),('Kernel','https://dlmf.nist.gov/10.9#E1')])


begin(19,'Reciprocal field   /   Sharp power for a normalized reader','An explicit pulse attains the energy order','This is an example in the reciprocal current field. The arithmetic exchange has not been shown to prepare the pulse or to choose its strength.')
p('Use f(x) = 2(x/a)(1 − x/a) on its interval and the corresponding g of width c. The zero extensions are current limits of interior smears. Both waves have unit norm. For width one the transform is 2 exp(ip/2) j<sub>1</sub>(p/2)/p. Integrate the derivative of j<sub>0</sub>² + j<sub>1</sub>², equal to −4j<sub>1</sub>²/z at argument z, to obtain this normalization.')
equation(r'I=|{\rm Im}\langle\xi_f,\eta_g\rangle|=\frac{\pi r}{9}\sum_{n\geq0}\frac{(-r)^n}{(n!)^2}\left(\frac{6}{(n+2)(n+3)}\right)^2,\qquad 0<r\leq1.',15.7)
p('The integral of each polynomial moment gives the displayed series. Its sum without the prefactor lies between 1 − r/4 and 1. Write with W(±αξ<sub>f</sub>) and read the effect on page 18. Weyl conjugation and Parseval applied to the derivative of f give')
equation(r'C=e^{-1/2}|\sin(2\alpha I)|,\qquad E_+=\alpha^2\pi\int|f^\prime|^2=\frac{4\pi\alpha^2}{3a}.',16.8)
equation(r'\alpha=\frac{9}{4r}\quad\Longrightarrow\quad C\ \longrightarrow\ e^{-1/2},\qquad E_+=\frac{27\pi}{4ar^2}.',17)
table([('Width ℓ','Unit pulse C','Scaled pulse C','Energy of pulse','Floor at C = ½')]+[(r['width'],f"{float(r['unit_signal']):.3g}",f"{float(r['scaled_signal']):.5f}",f"{float(r['energy']):.4g}",f"{float(r['energy_floor_half']):.4g}") for r in data('reciprocal')[:7:1] if r['width'] not in ['0.5','0.125']],[79,91,110,112,U-392],row=22)
p('Here a = c = ℓ and κ = 1. The last column inverts the general bound of page 18 with a unit reader. A zero there means the estimate gives no positive floor at that width.')
note('Equal widths','For this reader class, maintaining a fixed signal such as 1/2 costs mean positive null energy of order ℓ to the power −5. The exponent is sharp. The table does not optimize its coefficient or establish this price for all possible readers.')
end([('Reciprocal dynamics',paired(3)),('Bessel functions','https://dlmf.nist.gov/10.51'),('Coherent energy',em(12))])


begin(20,'Verification   /   Separating proofs from examples','What the calculations check','The accompanying program checks the numerical inequalities with rational bounds. Separate floating-point calculations test the identities and physical scales in examples.')
heading('The window and the full exchange')
p('The shell integral routine uses exact rational endpoints for intersections of shifted windows. It encloses logarithms by 28 terms of the inverse hyperbolic tangent series at argument at most 1/3, rounding outwards. For the tail above shell 64 use L<sub>m</sub> ≥ 2<super>m</super>/(m+1) from the binomial coefficients. Take lower or upper endpoints according to each inequality.')
table([('Window quantity','Approximate value','Role in the calculation'),
       ('λ at 3/2','0.00561346','First exchange weight'),
       ('a₁, a₂, a₃','0.157767, 0.111629, 0.055784','Coherent source amplitudes'),
       ('dE, dP','0.109560, 0.135543','Writer and reader biases'),
       ('|D₂|, |D₃|, |D₂₃|','0.465122, 0.064956, 0.058531','Transmitted biases')],[123,170,U-293],right=[],row=23)
p('The time estimates use 0.40546 &lt; log b &lt; 0.40547 and alternating polynomial bounds. The table on page 4 checks the missing rational labels for the three sums. The stored decimal values summarize computations made before rounding.')
heading('A separate 216-state calculation')
p('Use 1, 3/2, 9/4, 27/8, 2 and 3 on the first two arms and their squares on the third. Use inverse-label densities on one and three and the uniform law on two. Weight each exchange by the cube of its admissible fraction. Exponentiate the full matrix. At unit time the six means have the signs on page 6. The computed odd contrast is about 0.00008006 in this different system.')
p('Calculate the signed output both by forward density evolution with a partial trace and by applying the reduced reader. They agree to absolute tolerance 10<super>−13</super>. The checks include the single harmonic and all six binary success tests. Independently rotating four inputs verifies the phase weights on page 9 and both exact cancellations. The finite model does not bound the arithmetic probabilities.')
heading('Geometry checks')
p('A two-block matrix test verifies the controlled Pauli construction. Direct quadrature and Bessel series agree for the reciprocal current pulse. The program checks the local derivative on page 18 and the energy scaling on page 19. The infinite-algebra arguments are analytic.')
end([('Earlier enclosures',rec(17)),('Window integrals',front(7)),('Calibration',rec(7))])


begin(21,'Conclusion   /   The missing physical identification','What the interaction can establish','The same arithmetic coupling generates distinct noncommuting components. An inference from those components to two spatially informative null directions requires additional evidence.')
table([('Information supplied','What follows','Pages'),
       ('Internal exchange, fixed times','Every whole-record split admits tests','4–6'),
       ('Return with a middle phase','One phase law on all three records','7–9'),
       ('Whole arms on both lines','Overlap in both projected intervals','10'),
       ('Common origin and boost','Record assignment can still vary','11'),
       ('Participation on both lines','No uniform lower bound follows','12'),
       ('Shrinking with bounded energy','The specified means vanish','13'),
       ('Reciprocal field, fixed state','Opposite-edge means vanish','14–17'),
       ('Normalized opposite Weyl reader','Signal at a sharp energy order','18–19')],[210,232,U-442],right=[2],row=23)
heading('What would settle the original localization problem?')
p('One route is to recover an assignment from how the unmodified records respond to independently reconstructed cut translations. One must show that both directions are used, the active records cannot be weakened as on page 12, and the necessary calibrated tests remain accessible. Page 6 then removes the need to privilege any one of the three divisions.')
p('A second route is to derive a two-direction estimate directly in a common field without a tensor assignment. Pages 14–19 identify obstacles for a fixed finite number of reciprocal channels. Increasing the number of channels, changing the clock, or allowing other readers requires a new analysis.')
note('Next question','Do the original arithmetic position measurements and the response of each whole record to two independently reconstructed families of cuts determine which direction it occupies, with a lower bound stable under refinement?')
p('A common middle cut alone still leaves the physical locations of the endpoint apparatus, its replacement equipment and any transverse coordinates unresolved. The experiment establishes no physical radius, total energy or universal entropy coefficient.')
end([('Location problem',rec(18)),('Second cut',cut(17)),('Complementary translations',paired(4)),('Null entropy bound',bound(3))])
c.save()
with fitz.open(tmp/'body.pdf') as pdf:
    for pg,rect,data in formulas:
        with fitz.open(stream=data,filetype='pdf') as src:
            pdf[pg].show_pdf_page(rect,src,0)
    pdf.save('null-writes.pdf',garbage=4,deflate=True,use_objstms=1)
with fitz.open('null-writes.pdf') as pdf:
    for pg in pdf:
        assert len(pg.get_links())>=3 and '\ufffd' not in pg.get_text()
        assert all(ch[1] for span in pg.get_texttrace() for ch in span['chars']),pg.number+1
scratch.cleanup()
