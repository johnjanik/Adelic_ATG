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
    text(R,36,'NULL DIRECTIONS    /   %02d  OF  20'%i,'SB',8.1,grey,'right')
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
       ('A sign sent through a reset','A phase reversal isolates a probability difference','7–8'),
       ('Physical location','Placement is free and confinement costs energy','9–12'),
       ('Two translations on one field','Vacuum commutators across cuts decay','13–18')],[156,287,U-443],right=[2],row=24)
p('For two unit legs, a direct diagnostic on the surviving record gives an odd part of the sign contrast above 3 × 10<super>−10</super>. This is an absolute lower bound on ideal probabilities. A practical experiment may need far more sensitivity than the word “nonzero” suggests.')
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
p('Transport the writer forward to the middle in the state evolution convention. Pull the future reader back to the same cut. These are histories on the two sides of the replacement. The replacement itself is irreversible. Pages 7–8 compute what survives it.')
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
p('Divide the bracket by t+s. Its leading term is at least (1 − ω²/24)² sin(3ω)/2. Since r(t) ≤ tr(1), d<sub>E</sub> ≤ d<sub>P</sub> and 2ts ≤ t+s, the error after division is at most r(1)/d<sub>E</sub> + r(1)²/(2d<sub>E</sub>d<sub>P</sub>). The enclosed constants on page 19 give the table.')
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
end([('Reset protocol',rec(3)),('Return probabilities',rec(8)),('Contact test',prior(4))])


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
