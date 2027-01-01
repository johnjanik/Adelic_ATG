from pathlib import Path
import csv, tempfile
scratch=tempfile.TemporaryDirectory(prefix='atg-coherent-cuts-')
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
c.setTitle("A coherent transition at two cuts")
c.setAuthor("Adelic ATG · black hole information")
c.setSubject('Arithmetic exchanges, independent replicas and directional variance')
M=48; R=W-M; U=R-M
ink='#142D42'; teal='#096B63'; orange='#97411F'; grey='#435E70';line='#C9DAD9';pale='#EDF6F4';faint='#F5F7F9';light='#F9EFE8'
formulas=[]
revision='f9f4cc94db5ee15103e34b952a6e69a9c0f8e221'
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
    text(M,36,'ADELIC  ATG     /     BLACK HOLE INFORMATION','SB',8.1,teal)
    text(R,36,'COHERENT TRANSITIONS    /   %02d  OF  24'%i,'SB',8.1,grey,'right')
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
    text(M,807,'Adelic ATG   /   A coherent transition at two cuts','Sans',8.1,grey)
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

response=lambda pg:note_link('cut-response',pg)
repl=lambda pg:note_link('replicas',pg)
inc=lambda pg:note_link('inclusions',pg)
prep=lambda pg:note_link('preparation',pg)

begin(1,'Result   /   Directional information in an arithmetic exchange','A coherent transition at two cuts','Can the same matter dynamics expose an individual rational transition while retaining a fixed fraction of the position signal along each reconstructed null direction?')
note('An obstruction and a conditional construction','The original dynamics do not force this. They hide a transition even when all position histories are given. With an independently addressable exchange of matching records between replicas, a forward test and a return test recover a fixed share of the directional signal of the original doubling bit.')
p('An accessible transition can have almost no response in the reference state while its source projection has a large response.')
table([('Question','Finding','Pages'),
       ('Can the old data identify an arrow?','A sign hides every new label','4, 21'),
       ('Can position weight be missed?','Over one eighth in a fixed example','5–6, 20'),
       ('Does normalizing cure weak response?','A direct test can lose almost everything','7–8'),
       ('What protects the signal?','Compare a forward and a return test','9–10'),
       ('Can the exchange supply these?','Yes, given a specified replica operation','11–18'),
       ('How much geometry follows?','The bound concerns particular sources','19–24')],[205,239,U-444],right=[2],row=23)
heading('The bound at the center of the construction')
p('For a transition W with source P = W*W, let W′ be its translate by either cut and P′ its translated source. In the common vacuum Ω, an equal mixture of two coherent success tests has probability at least')
equation(r'\frac{1}{16}\Vert(P-P^\prime)\Omega\Vert^2.',19)
p('The estimate includes preparation probabilities and holds even when P and P′ fail to commute.')
note('What the result costs','Arithmetic comparisons allow a matched swap of equally prepared records. The existing Hamiltonian does not implement that swap by itself. Access to ordered observations and the ability to implement a specified coherent instrument are distinct requirements.',True)
end([('Starting question',response(21)),('Original return',write(9)),('Position tests',response(4)),('Replica comparisons',inc(12))])


begin(2,'Definitions   /   Which variance is being preserved?','Fix the observable and the comparison','Use two named cut translations on the same measured system. The result compares a transition to its own source on each axis separately. No common physical length scale is required.')
p('Write T<sub>j</sub>(a) = exp(iaP<sub>j</sub>) for the group recovered from the modular comparisons in direction j = u,v. It fixes the reference vector Ω. Write A′ for its conjugation of A. For a position projection B, two ordered Lüders readings disagree with probability')
equation(r'D_j(B,a)=\Vert (B^\prime-B)\Omega\Vert^2=\Vert(T_j(a)-1)B\Omega\Vert^2.',16.5)
p('A single vacuum histogram is invariant. The mismatch sees the motion. Its average determines the directional variance d<sub>j</sub>. Use the same squared-vector definition for any bounded X.')
equation(r'd_j(X)=\Vert(1-\mathbf{1}_{\{0\}}(P_j))X\Omega\Vert^2,\quad d_j(B)=\lim_{L\to\infty}\frac{1}{2L}\int_0^L D_j(B,a)\,da.',15.8)
p('This is the mean ergodic theorem. In the product of two current nets the invariant part is the vacuum slice over the translated line. Thus d<sub>j</sub>(B) is the squared norm of the part exciting that line. It can be less than the variance p(1−p), p = ω(B). A part exciting both lines contributes to both directional variances.')
heading('Three distinct standards of success')
table([('Standard','Meaning'),
       ('Relative observation','Recover the ordered correlation of W with its translate.'),
       ('Signal retention','Bound success below by a fixed multiple of D on each axis.'),
       ('Absolute sensitivity','Give a positive signal even as the apparatus is refined.')],[142,U-142],right=[],row=23)
p('Relative observation can quantify invariance as well as motion. A fractional bound gives no positive absolute detection rate on an axis where the source does not move. For a pure bit localized within one interval, the earlier spectral estimate gives D at two widths above 1.81 times its variance.')
note('Data used throughout','The reference states and marked position events are those of the original window. Counterexamples use allowed placements in the product current net. The main two-test inequality itself uses no product structure on the two directions.')
end([('Directional weights',response(6)),('Two-width estimate',response(5)),('Modular steps',cut(4)),('Product currents',em(17))])


begin(3,'Arithmetic input   /   The original experiment','What the joint exchange generates','The arm labels are distinguished. Use ψ on arms one and three and the normalized trace τ on arm two. Both states first take the coefficient of the identity arrow.')
p('In the following window y has finite Haar measure normalized on the profinite integers. Write L<sub>n</sub> for the least common multiple up to n. Constants V and Z normalize the two measures.')
equation(r'0<x\leq1,\quad y\in L_{\lfloor 1/x\rfloor}\widehat{\mathbb{Z}},\qquad d\tau=\frac{dx\,dy}{V},\qquad d\psi=\frac{dx\,dy}{Zx}.',16.3)
p('The partial isometry w<sub>q</sub> multiplies both coordinates by q where both ends remain admissible. Let P<sub>q</sub> be its source, Q<sub>q</sub> its range and h<sub>q</sub> the trace of the source. Haar measure is invariant on the arrow. The ψ density gains the factor 1/q. For positive integers n the source is exactly x ≤ 1/n.')
equation(r'J_q=w_q\otimes w_q\otimes w_{1/q^2},\quad \lambda_q=h_q^2 h_{q^2},\qquad G=\sum_{q>1}\lambda_q(J_q+J_q^*).',15.8)
equation(r'R=-\log x,\quad K=R_1+R_3+G,\quad B_i=P_2^{(i)}.',16.5)
p('Keep the unit coupling and the same internal modular evolution. The symbol P with a numeric rational subscript denotes an arithmetic source, distinct from the generators on page 2.')
heading('There is a selection rule')
p('Products of positions and the joint arrows have degrees (r,r,1/r²). The degree projections are normal Fourier projections for the rational action. Bounded strong closure cannot create a missing degree. Even allowing all permutations of the roles inside one copy, the product of the three labels remains one.')
p('In particular the single-arm transition of degree (2,1,1) is missing. The selection rule alone concerns the internal algebra. The cut translations may act outside it. To establish nonidentification with the cut histories also given, one needs the stronger example on page 4.')
note('What we seek','The operator w<sub>2</sub> has exactly the earlier half-window bit as its source. This makes it the first natural candidate for a quantitative comparison on each of the three arms.')
end([('Window',window(3)),('Position source',response(3)),('Pulse',response(9)),('Joint label rule',response(14))])


begin(4,'First obstruction   /   Two realizations of the same data','A hidden sign survives the old controls','The example fixes all joint exchanges, all role orderings inside the same copy, and the earlier 3/2 and 9/4 single-arm preparations. Both ambient cut families stay fixed.')
p('Place the first two arms on u and the third on v. On each finite coordinate let χ be the quadratic sign of its first nonzero unit digit modulo 23. Its mean is zero because the window depends only on valuations. Define two signs on the original records.')
equation(r'H=(-1)^{\sum_i(v_2(y_i)+v_3(y_i))},\qquad S=\prod_i \chi(y_i),\qquad U=\frac{1+S}{2}+H\frac{1-S}{2}.',15.7)
p('Both H and S are unchanged when the product of the multipliers is one. The sign χ is multiplicative on nonzero 23-adic coordinates after removing the valuation. Both 2 and 3 are squares modulo 23, witnessed by 5 and 7. Multiplication by 3/2 preserves both signs on any single arm. Multiplication by 2 preserves S and reverses H.')
heading('Change the record embeddings by conjugation with U')
p('The diagonal unitary preserves the product reference state and fixes every position, G, K and their internal histories pointwise. Any products of cut translates of these same fixed operators agree as well. The statement remains true on independent copies with U on each, including permutations of whole copies.')
equation(r'U w_2^{(1)} U^*=w_2^{(1)} S.',19)
p('In the first realization w<sub>2</sub> on arm one is invariant along v. In the second realization its v vacuum slice vanishes by the third sign. Its v weight becomes its entire source mass ψ(P<sub>2</sub>), approximately 0.28436. The same argument applies to a real quadrature. Page 21 covers every individual rational label outside the old powers. Thus even the relative cut response can differ with the old observations held fixed.')
note('Boundary of the example','Tests include the displayed positions, joint pulses, old marked preparations and ordered histories of those operators. Applying a separately specified operation that exchanges one arm between copies can distinguish the realizations. Whether this operation is available is exactly the issue on page 11.',True)
end([('Earlier sign',response(13)),('Fair digits',origin(3)),('Original preparations',write(2)),('Replica averaging',repl(9))])


begin(5,'Second obstruction   /   A fixed positive share','Where the third arm cannot move','On the third arm the actual exchange uses only squares of rational multipliers. There is a region of positive measure on which every such nonidentity transition vanishes in both orientations.')
p('Call a finite coordinate squarefree when its valuation is at most one at every prime. Start above x = 1/4. For a reduced square (a/d)² to act with d &gt; 1 one needs divisibility by a prime square. With d = 1 and a ≥ 2 the real output is above one. The same reasoning includes the inverse multipliers.')
heading('An explicit matrix corner crossing the half-window')
equation(r'E=\{1/3<x\leq1/2,\ v_2(y)=1,\ v_3(y)=0,\ v_p(y)\leq1\ (p\geq5)\}.',15)
p('These points are admissible since the required finite divisor is 2. Send them by 3/2 to a set F in the top shell. This removes the 2 and adds one 3. The image is again squarefree. Thus E and F lie on opposite sides of the original bit and both are missed by every third-arm step.')
equation(r'T=w_{3/2}E,\qquad T^*T=E,\quad TT^*=F,\quad H_0=E+F.',17)
p('The indicated partial isometry identifies the equal-trace corners. It belongs to the arithmetic algebra. It is not a square step of this pulse. By independence of Haar coordinates, the finite density of E and the two weighted masses are')
equation(r'c=\frac{1}{4}\frac{2}{3}\prod_{p\geq5}(1-p^{-2})=\frac{3}{2\pi^2},\quad \psi(E)=\frac{c\log(3/2)}{Z},\quad \psi(F)=\frac{2}{3}\psi(E).',16.8)
table([('Quantity','Value to nine decimals'),
       ('Haar density of the finite condition', '0.151981775'),
       ('Trace of either subprojection', '0.042048344'),
       ('Arithmetic probability of their union', '0.106037815'),
       ('Arithmetic probability of E given the union','0.600000000')],[300,U-300])
note('Scope of this obstruction','Here the tested transitions are those in the displayed exchange with fixed roles. Relabeling the third arm as an ordinary arm can remove this obstruction. The symmetry on page 4 survives such internal relabeling.',True)
end([('Arithmetic window',window(3)),('Exchange',response(9)),('Role of 3/2',write(2))])


begin(6,'Second obstruction   /   A fixed positive share','A moving bit with silent pulse steps','Begin with the three complete records on the u line. Use the product current realization, with the original arithmetic state as the vacuum restriction. Place an independent two-level system on v.')
p('Inside H<sub>0</sub> the matrix units E,F,T,T* split off a two-dimensional index. The conditional arithmetic state factors as diag(3/5,2/5) times the normalized state of the E corner. Off-diagonal blocks have zero expectation. Transport by T multiplies every diagonal expectation there by 2/3, by the density rule on page 3.')
p('Use the same two weights on v. A local thermal oscillator of geometric ratio 2/3 gives these weights on the parity index after grouping levels 2n and 2n+1. Write e for the even projection. Swap these two matrix indices only on H<sub>0</sub>, leaving its complement alone. This conjugation embeds every arithmetic operator and preserves its state, including the vanishing of inter-block means.')
equation(r'B_3\longmapsto (B_3-E)\otimes 1+H_0\otimes e,\qquad d_v(B_3)=\psi(H_0)\frac{6}{25}.',16)
p('Every nontrivial third square step kills H<sub>0</sub> on both sides. The steps, all the J<sub>q</sub> and G remain entirely on u. The free diagonal need not stay there. It commutes with positions on the isolated block, where G vanishes.')
heading('A quantitative separation')
equation(r'\frac{d_v(B_3)}{\psi(B_3)(1-\psi(B_3))}=0.125056327\ldots>\frac{1}{8},\qquad d_v(J_q)=0.',17.2)
p('At twice the localization width of e, the mismatch of B<sub>3</sub> is that of e multiplied by ψ(H<sub>0</sub>). The earlier spectral estimate gives a mismatch above 0.0462. The placement works at every rational cutoff and for the infinite pulse. Page 20 gives a smaller block that also misses every power of the earlier 3/2 step.')
note('Both axes are available','The two ambient current inclusions can be kept fixed. If the full finite-coordinate position algebra is observed, H₀ is available as a limit. Its u boost history generates a factor, as on page 17 of the cut study. Sandwich H₀ times e by that factor. Full central support then gives e itself, with no need for a translated probe.')
end([('Local representation',detect(20)),('Oscillator',detect(8)),('Spectral estimate',response(5)),('History proof',response(17))])


begin(7,'Third obstruction   /   The state on which the test acts','Expose even the individual arrows','Suppose an instrument can use every single-arm dilation and both of its quadratures. Direct comparison on the initial reference vector alone can still have arbitrarily small relative sensitivity.')
p('Use the second arm with its trace τ. Represent its finite factor on its tracial Hilbert space by left multiplication. Identify an orthonormal basis of unitary elements with the number basis of a local oscillator on u having vacuum weights 2<super>−n−1</super> for n ≥ 0. Each basis element presents the state τ for left multiplication. Thus the oscillator mixture gives exactly τ.')
heading('Choose the low modes of this representation')
p('Take powers of two d,m ≥ 2. Split the real position into m equal trace bins s in increasing order. Divide each into d equal parts r. Use the dm diagonal Walsh signs on these cells, where u and v below denote real characters of binary vector spaces.')
equation(r'e_{k l}=u_k(r)v_l(s),\qquad 0\leq k<d,\quad 0\leq l<m,\quad v_0=1.',16)
p('Complete these to a unitary orthonormal basis. Equal-trace cells give matrix units. Use products of a cyclic shift with the diagonal signs in that matrix factor and tensor with finite Pauli strings in the hyperfinite corner. Orthogonality follows by taking the trace first over the shifted cells.')
p('Put the d signs with l = 0 in the lowest modes. Let L project onto the other d(m−1) displayed signs. Choose a fair local sign S on the independent v line. Conjugate the embedding by the unitary')
equation(r'\mathcal{U}=(1-L)\otimes 1+L\otimes S.',19)
p('It preserves the product restriction to the oscillator and sign algebra since L is diagonal in the number basis. The other arms use independent u channels. Changing d and m varies the embedding, with the same original arithmetic law and ambient cuts.')
note('Why this choice matters','The lowest d modes carry total probability 1−2<super>−d</super>. Multiplying by a position event can send these vectors into L. An operator with zero arithmetic diagonal cannot do so.')
end([('Oscillator',detect(8)),('Trace representation',detect(20)),('Other placements',response(16))])


begin(8,'Third obstruction   /   Response after normalization','How much of the signal can disappear?','For a left multiplication operator A, the part tagged by the fair sign is precisely the part crossing between L and its complement. Its squared norm in the oscillator state gives the v weight.')
equation(r'C_A=LA(1-L)+(1-L)AL,\qquad d_v(A)=\omega_u(C_A^*C_A).',16.3)
p('If the conditional expectation of A onto the position algebra vanishes, Ae<sub>k0</sub> is orthogonal to every diagonal function. This follows by bimodularity of the expectation. Hence C<sub>A</sub> kills the lowest d modes. On every other basis vector its squared norm is bounded by τ(A*A). For every cut step a,')
equation(r'd_v(A)\leq2^{-d}\tau(A^*A),\qquad \Vert(A^\prime-A)\Omega\Vert^2\leq4d_v(A)\quad(j=v).',16)
p('For B = B<sub>2</sub>, put p = τ(B) and δ = mp − floor(mp). On each low mode the projection LB e<sub>k0</sub> is u<sub>k</sub> times the centered bin means of B. Only one bin can have internal variance. Dropping the higher modes gives')
equation(r'd_v(B)\geq (1-2^{-d})\left[p(1-p)-\frac{\delta(1-\delta)}{m}\right].',18)
rows=data('contrast')
table([('d = m','Position share above','Direct arrow share at most')]+
      [(r['low_modes'],f"{100*float(r['fraction_floor'])//.01/100:.2f}%",'2^−'+r['low_modes']) for r in rows[1:6]],
      [80,198,U-278],row=21.5)
p('At 64 modes more than 98.8% of the position variance is on v. The v weight of any normalized off-diagonal transition is below 5.5 × 10<super>−20</super>. The estimate includes arbitrary linear combinations with zero diagonal, even when coefficients are rescaled.')
note('Limit of the argument','This rules out a universal direct comparison on the initial state. The same small bound need not hold after the transition has acted. That distinction gives the positive result on the next page.',True)
end([('Directional variance',response(6)),('Weak placements',write(12)),('Arithmetic factors',detect(20))])


begin(9,'Positive result   /   A general inequality','Use the forward and the return together','There is a way to retain the signal with no commutativity assumption and no lower bound on the weight of the input. It compares two orders of the same transition.')
p('Let W be a partial isometry, P = W*W, and use the translated W′ and P′ in the same representation. Test two squared norms on the reference vector.')
equation(r'f=\Vert(W-W^\prime)\Omega\Vert^2,\qquad r=\Vert(W^*-W^{\prime *})W\Omega\Vert^2.',17)
p('One compares the outgoing amplitudes directly. The other first applies W, then compares the two returns. No normalization of the post-transition state occurs. The exact factorization is')
equation(r'P-P^\prime=(W^*-W^{\prime *})W+W^{\prime *}(W-W^\prime).',18)
p('Since W′ is a contraction, the triangle inequality gives √D ≤ √r + √f with D = D<sub>j</sub>(P,a). Apply weighted Cauchy–Schwarz for any positive coefficients A and B.')
equation(r'\frac{Af+Br}{8}\ \geq\ \frac{AB}{8(A+B)}D.',21)
heading('A probability including the cost of the first transition')
p('Choose one of the following success operators with equal probability. Each is a contraction, hence defines an effect by taking its adjoint times itself. Complete it to an instrument with the square root of the complementary effect.')
equation(r'M_1=\frac{W-W^\prime}{2},\qquad M_2=\frac{(W^*-W^{\prime *})W}{2}.',18)
p('The overall success probability is (f+r)/8 ≥ D/16. Its long-step Cesàro average is at least d<sub>j</sub>(P)/8 in the sense of a lower limit. A common scalar phase of W and its translate affects neither probability. The phases of the two arms of each comparison must be consistent.')
note('What is proved','This is a bound for realizable effects in the algebra containing the indicated operators. A physical implementation must still be supplied. It need not follow from a device reporting only the two separate transition probabilities.')
end([('Position mismatch',response(4)),('Ordered statistics',rec(3)),('Pulse returns',write(9))])


begin(10,'Positive result   /   Why the order matters','The return alone can also fail','The example on page 8 defeats a forward-only bound. An elementary calculation explains why reversing the transition on both possible outputs is insufficient as a general repair.')
p('Choose orthonormal e,g,z. Put h = ce + √(1−c²)g with 0 &lt; c &lt; 1. Use the two partial isometries and the following input.')
equation(r'W=|z\rangle\langle e|,\qquad W^\prime=|z\rangle\langle h|,\qquad \xi=\frac{e-h}{\sqrt{2-2c}}.',18)
p('The orthogonal map taking e to −h, h to −e and z to −z carries W to W′ and fixes ξ. The two source projections P,Q do not commute. Their squared difference acts by 1−c² on the plane of e and g.')
equation(r'D=1-c^2,\qquad \frac{\sum_{X=W,W^\prime}\Vert(W^*-W^{\prime *})X\xi\Vert^2}{D}=\frac{2(1-c)}{1+c}.',17)
p('Indeed each output has squared norm (1−c)/2, while the difference of the two return vectors from z has squared norm 2(1−c). The ratio tends to zero. The forward contribution is 2(1−c).')
rows=data('return_only')
table([('Overlap c','Source mismatch','Both returns / D','Combined success / D')]+
      [(r['overlap'],r['source_mismatch'],f"{float(r['reverse_sum_ratio']):.6f}",f"{float(r['combined_ratio']):.6f}") for r in rows[1:5]],
      [88,125,130,U-343],row=23)
p('One must distinguish two experiments. A Lüders mismatch uses P(1−Q)P + (1−P)Q(1−P) = (P−Q)². Replacing the second term by Q(1−P)Q can lose the entire uniform bound.')
note('Scope of the check','This three-dimensional example tests an operator argument. It does not purport to be a half-sided modular inclusion. The general inequality on page 9 applies also to the noncommuting cut translates of the current model.',True)
end([('Lüders mismatch',response(4)),('Record algebra',rec(4)),('Cut data',cut(3))])


begin(11,'Reconstruction   /   Separate one arm','Which replica operation would suffice?','The product state itself provides a match for every role. The operational question is whether one can address the matched factors before comparing the two cuts.')
p('Use independent copies A and B of the three-arm system. On the target choose arm i in A. Exchange that entire factor with an ordinary arm k of B having the same state. Leave the other ordinary arm l and the square arm of B untouched.')
table([('Target i','Its state','Exchange with k','Filter on l','Role change'),
       ('1','ψ','1','2','No'),('2','τ','2','1','No'),('3','ψ','1','2','Yes')],[80,80,116,103,U-379],right=[],row=23)
p('Write Σ for this involutive automorphism of the tensor product. It preserves the trace and the product arithmetic state and intertwines its modular group. Its fixed algebra has a unique state-preserving conditional expectation.')
equation(r'\mathcal{E}(X)=\frac{X+\Sigma(X)}{2}.',19)
p('Averaging gives a positive unital bimodule projection. For uniqueness, pair the difference between any two such outputs with its adjoint in the fixed algebra. Bimodularity and faithfulness give zero squared norm. This uniqueness concerns a specified inclusion.')
heading('How to address the desired operator')
equation(r'L_q=\Sigma(1\otimes J_q)=W_{i,q}^{A}\otimes V_q^B,\qquad V_q=w_q^{(l)}w_{1/q^2}^{(3)}.',16)
p('Here W<sub>i,q</sub> is w<sub>q</sub> acting on the selected target arm and V<sub>q</sub> is the identity on k. Subtract the original exchange on B from twice its average to recover L<sub>q</sub> by linear observations. The last row of the table uses equality of the two ψ laws across different roles.')
note('The exact premise','The earlier site inclusions admit this full-factor construction for specified matches. Their restriction to classical labels alone does not furnish the operation on coherences. A permutation of whole copies also fails to supply it. No claim of an inner swap in a finite factor is needed.',True)
end([('Site inclusions',inc(12)),('Observation closure',repl(9)),('Conditional expectations',takesaki)])


begin(12,'Reconstruction   /   Exact label access','Read a correlation across either cut','Translate the entire target copy A along a named cut. Leave the partner B fixed. The translation may mix all three arms of A. No separate motion of a single arm inside A is needed.')
p('Take W = W<sub>i,q</sub>, L = L<sub>q</sub> and m<sub>+</sub> = ρ<sub>B</sub>(V<sub>q</sub>*V<sub>q</sub>). The latter is a known positive probability. For a rational q, small intervals inside individual real shells and sufficiently divisible finite coordinates give positive source measures. Product preparation gives the ordered complex correlation')
equation(r'\omega(L^*L^\prime)=m_+\,\omega_A(W^*W^\prime),\qquad L^*L=P_{i,q}^A\otimes V_q^*V_q.',16.4)
p('Thus a correlation of the joint operators reads out the single transition relative to its own translate. The common phase cancels. Applying page 9 to L gives a success probability at least m<sub>+</sub>D<sub>j</sub>(P<sub>i,q</sub>,a)/16, including the partner probability. For q = 2 the smallest m<sub>+</sub> exceeds 0.00108.')
heading('Where the specified label comes from')
p('With access to the marked diagonal flow on ordinary arm l, conjugation multiplies J<sub>r</sub> by exp(−it log r). Cesàro selection therefore yields')
equation(r'\lim_{T\to\infty}\frac{1}{T}\int_0^T e^{it\log q}e^{itR_l}G e^{-itR_l}\,dt=\lambda_q J_q.',18)
p('Absolute summability permits the norm limit, even though labels accumulate. This is a limiting observation with a known nonzero coefficient. The finite-resolution construction below avoids the need to resolve every nearby frequency.')
note('Linear reconstruction and ordered data','For a word with n occurrences of L or its adjoint the substitution on page 11 has sum of absolute coefficients at most 3<super>n</super>. It recovers that word if the corresponding mixed orders are available. Measuring just the marginal output of an averaged channel does not in general supply those products.')
p('The total rational degree is still conserved across copies. The construction reads a relative phase, leaving the absolute phase of an isolated charged arrow undetermined.')
end([('Marking',mark(3)),('Replicated observations',repl(9)),('Two-copy statistics',prep(3)),('Pulse',response(9))])


begin(13,'Finite resolution   /   A filter using the original position','Select doubling by its two endpoints','Use only the ordinary arm l of the partner, the one left alone in the exchange on page 11. This permits a filter before the exchange or the average. Either operation leaves these position tests unchanged.')
p('Partition the upper half of the real window into m equal cells. Match each output cell with its halved input cell. Write p for the corresponding position projection on the partner.')
equation(r'I_n=\left(\frac{n}{2m},\frac{n+1}{2m}\right],\qquad F_m(X)=\sum_{n=m}^{2m-1}p_{I_n}X p_{I_n/2}.',18)
bar(M,y,U,93,faint)
for h,tag,x0,x1,lo,hi in [(21,'Input x',M+120,M+300,'1/4','1/2'),(66,'Output 2x',M+120,M+480,'1/2','1')]:
    text(M+13,y+h+4,tag,'SB',9.2,ink)
    size=(x1-x0)/4
    for i,col in enumerate([teal,'#72A8A0',orange,'#D08F6F']):
        bar(x0+size*i,y+h-6,size-1,12,col)
        text(x0+size*(i+.5),y+h+3,str(i+1),'SB',8,'#FFFFFF','center')
    text(x0-8,y+h+3,lo,'Sans',8,grey,'right')
    text(x1+4,y+h+3,hi,'Sans',8,grey)
for i in range(4):
    segment(M+120+(i+.5)*45,y+28,M+120+(i+.5)*90,y+59,grey,.8)
y+=104
p('For four cells the diagram shows which endpoints are paired. Orthogonality on both sides makes F<sub>m</sub> a contraction in operator norm. This is a coherent sum of compressions. Keeping a classical bin record can change the resulting operation.')
p('The output lies above 1/2, the input at or below it. All reverse labels of G vanish. The entire q = 2 contribution survives on 1/4 &lt; x ≤ 1/2 on arm l. No part of the target source P<sub>2</sub> is clipped by this selection.')
heading('Relation to actual position histories')
p('For the internal dynamics α<sub>t</sub> generated by K, the derivative of a diagonal input projection at zero is i[G,p]. Sandwich this derivative as follows and sum the cells.')
equation(r'\frac{1}{i}p_{I_n}\left.\frac{d}{dt}\alpha_t(p_{I_n/2})\right|_{t=0}p_{I_n/2}=p_{I_n}G p_{I_n/2}.',16.7)
p('Thus the operator belongs to the norm closure of ordered histories with arbitrary time resolution. For the finite-time approximation and its cost see page 18.')
end([('Original positions',response(3)),('Pulse generator',response(9)),('Position detectors',detect(13))])


begin(14,'Finite resolution   /   A uniform estimate','Bound every competing rational label','Even infinitely many labels fit inside a fixed bin tolerance. Their total coefficient is small. An additional orthogonality argument on page 16 keeps them from canceling the desired signal.')
p('For q = a/d &gt; 1 in lowest terms to pass, z = qx and 2x must lie in the same upper cell. Their distance is less than 1/(2m) and z &gt; 1/2. Hence')
equation(r'\frac{|a-2d|}{a}=\frac{|z-2x|}{z}<\frac{1}{m}.',19)
p('Except for q = 2, the numerator a must exceed m. At fixed a the allowed denominators lie in an interval of length a/m, so there are at most a/m+1. The full arithmetic source has real width at most d/a and finite measure at most 1/d. Apply the same estimate to q².')
equation(r'h_q\leq\frac{1}{Va},\qquad\lambda_q\leq\frac{1}{V^3a^4}.',18)
p('Compare each decreasing power sum with its integral from m. The sum of the competing coefficients has the following uniform cap.')
equation(r'\sum_{q\ne 2:\, F_m(J_q)\ne0}\lambda_q \leq\frac{1}{V^3}\sum_{a>m}\frac{a/m+1}{a^4}\leq\epsilon_m=\frac{5}{6V^3m^3}.',17)
rows=data('bins')
table([('Cells','Candidates with a < 160','Cap for all a (approx.)')]+
      [(r['cells'],r['competing_labels_below_160'],f"{float(r['tail_cap']):.5g}") for r in rows[1:]], [75,226,U-301],row=21.8)
p('The middle column tests only real overlap. Finite divisibility can eliminate candidates. The cap uses every numerator, including those above the enumerated range.')
note('The scale used below','Take N<sub>m</sub> = λ<sub>2</sub> + ε<sub>m</sub> and η = λ<sub>2</sub>/N<sub>m</sub>. The filtered exchange divided by N<sub>m</sub> is a contraction. At 64 cells η exceeds 0.94478. This normalization defines a proposed measurement. A device that implements it for free has not been derived.')
end([('Haar estimate',response(20)),('Earlier tails',front(9)),('Exchange coefficients',front(7))])


begin(15,'Finite resolution   /   A coherent instrument','Use two fresh partners','Prepare one target A and independent partners B,C in the original law. Only A is translated. The letter D in a subscript on this page denotes either partner.')
p('Let V<sub>q,m</sub> be V<sub>q</sub> with its ordinary factor l filtered by F<sub>m</sub>. Use s = 1 for the exchange across copies or s = 1/2 for the operator given by the fixed-algebra expectation. With identities suppressed and W<sub>q</sub> acting on arm i, define')
equation(r'L_D=\sum_{q>1}\frac{\lambda_q}{N_m}\left[s W_q^A+(1-s)w_q^{(D,k)}\right] V_{q,m}^D.',18.4)
p('This is the normalized filtered operator after the indicated matching. It is a contraction by page 14 and convexity. Define L′<sub>D</sub> by translating A alone. The term involving just the partner then cancels from the difference.')
bar(M,y,U,100,faint)
text(M+14,y+20,'CHOICE','SB',8.5,grey)
text(M+125,y+20,'FIRST OPERATION','SB',8.5,grey)
text(M+302,y+20,'COHERENT COMPARISON','SB',8.5,grey)
for h,a,b,d in [(46,'1/2   Forward','Use A as prepared','Outgoing on A with B'),(79,'1/2   Return','Apply L on A with B','Return on A with fresh C')]:
    text(M+14,y+h,a,'SB',9,teal)
    text(M+125,y+h,b,'Sans',9.6,ink)
    arrow(M+257,M+289,y+h-3,orange)
    text(M+302,y+h,d,'Sans',9.6,ink)
y+=113
equation(r'M_1=\frac{L_B-L_B^\prime}{2},\qquad M_2=\frac{(L_C^*-L_C^{\prime *})L_B}{2}.',18.3)
p('Count failure of the first operation in the return branch as failure of that run. Use the same reference Ω for both runs. The unconditional success probability is')
equation(r'p_j(a)=\frac{1}{2}\left(\Vert M_1\Omega\Vert^2+\Vert M_2\Omega\Vert^2\right).',17.8)
note('Why take C fresh?','If the reverse operation reuses B, different label pairs can produce the same net degree on B. A fresh copy stores the two degrees in separate factors. This gives a positive contribution for the desired pair even before taking a high-resolution limit.')
end([('Independent copies',inc(12)),('Two-copy comparisons',prep(2)),('Position controls',response(11))])


begin(16,'Finite resolution   /   Proof of the retained share','Why nearby labels cannot cancel it','Work in the product of the three copies, allowing any joint placement within the target. No assumption on commutation of a target observable with its translated version is used.')
p('The partner state first takes the coefficient of the identity degree separately in each arithmetic factor. Filtering by positions does not change degree. Thus vectors from different labels on the untouched l arm are orthogonal. This is true even if their endpoint bins overlap.')
heading('Expand the two squared norms before discarding terms')
p('<b>Forward.</b> Only the crossed part remains in the difference. Distinct B labels are orthogonal. Keep q = 2, giving coefficient sη in the amplitude and the source mass m<sub>+</sub> in the squared norm.')
p('<b>Return.</b> The adjoint difference on C again leaves only the crossed part. Distinct ordered pairs of labels are orthogonal on the l arms of B and C separately. Inside a pair the uncrossed part of the first operation carries a nonidentity degree on B arm k. It is orthogonal to the crossed part, which has degree one there. Keep the crossed pair (2,2).')
equation(r'm_+=\rho_B(V_{2,m}^*V_{2,m}),\qquad m_-=\rho_C(V_{2,m}V_{2,m}^*).',16.8)
p('For f,r on page 9 with W = W<sub>i,2</sub> the two retained terms give the exact inequalities')
equation(r'A=(s\eta)^2m_+,\quad B=(s\eta)^4m_+m_-,\qquad p_j(a)\geq\frac{Af+Br}{8}.',17.4)
equation(r'p_j(a)\ \geq\ \frac{AB}{8(A+B)}\,D_j(B_i,a),\qquad j=u,v.',20)
p('All omitted terms are nonnegative after grouping by degrees. The proof works for any rational cutoff containing 2 and passes to the infinite norm-convergent series. No additive error competes with a weak directional signal.')
note('Identifying the contributing label','The bound guarantees a contribution from doubling. Observing success alone does not attribute the entire signal to doubling. For a separate measurement of that label one needs frequency selection or the limiting filter, as on pages 12 and 19.',True)
end([('Degree orthogonality',response(9)),('Replica observations',repl(9)),('Signal in each direction',response(6))])


begin(17,'Arithmetic constants   /   What the original state pays','The retained fraction on every arm','Write μ and h for the arithmetic and tracial source masses. The untouched ordinary arm has to double from the strip (1/4,1/2]. The third arm has to divide by four.')
equation(r'\Delta h=h_2-h_4,\qquad \Delta\mu=\mu_2-\mu_4,\qquad \lambda_2=h_2^2h_4=0.00024882239\ldots',16.3)
p('On the square arm the source has probability μ<sub>4</sub>/4 and the range has probability μ<sub>4</sub>. On the ordinary arm the trace is unchanged while the weighted range is half the weighted source. This gives the two partner masses.')
table([('Target','Source m+','Range m−','Source value','Range value'),
       ('1 or 3','Δh μ₄ / 4','Δh μ₄','0.00103090','0.00412359'),
       ('2','Δμ μ₄ / 4','Δμ μ₄ / 2','0.00165321','0.00330641')],[78,107,100,107,U-392],right=[3,4],row=23)
heading('With at least 64 matched cells')
p('These are conservative lower bounds on the coefficient of the directional mismatch D<sub>j</sub>(B<sub>i</sub>,a). The averaged column uses s = 1/2 and the crossed column s = 1. Both use the norm cap on page 14. The partner probabilities are included.')
table([('Target','Crossed','Averaged','Averaged, ready partners'),
       ('1 or 3','4.21 × 10⁻⁷','2.64 × 10⁻⁸','0.00508'),
       ('2','5.42 × 10⁻⁷','3.40 × 10⁻⁸','0.00508')],[85,106,113,U-304],row=23)
p('One can instead condition B on the source of V<sub>2,m</sub> and C on its range. These are diagonal events on untouched arms. This preserves degree orthogonality, leaves the target in its original law and replaces both masses by one. It gives the last column per prepared pair.')
equation(r'\mathbb{E}\,[\mathrm{inputs\ per\ ready\ pair}]=1/m_++1/m_-<1214.',17.5)
p('The last count assumes independent retries and storage of each successful partner. The original-state guarantee needs neither conditioning nor storage across retries.')
note('Meaning of the small constants','These are existence bounds. They do not forecast the actual count rate. Other labels can contribute and false attribution would matter if success were used to certify which label moved.',True)
end([('Crossing masses',response(10)),('Arithmetic calibration',front(7)),('State preparation',prep(3))])


begin(18,'Implementation   /   The role of the controls','How much depends on normalization?','A positive fraction already survives at one matched pair of input and output cells without dividing by the small label coefficient. Its size is very different from the normalized result.')
p('Use a scale N with norm of the filtered interaction at most N. Replace η everywhere by λ<sub>2</sub>/N. For one cell, sandwich G between the upper-half output and the strip input. The whole pulse has norm below 0.027 by the earlier sum bound. Either of the first two scale choices below is therefore valid.')
table([('Scale N','Cells','Lower factor for s = 1/2'),
       ('1, unscaled operator','1','1.27 × 10⁻²²'),
       ('0.027, full pulse cap','1','2.39 × 10⁻¹⁶'),
       ('λ₂ + ε₆₄, filtered cap','64','2.50 × 10⁻⁸')],[218,67,U-285],row=23)
heading('From histories to a derivative')
p('Take p to be the single projection of the whole input strip. F<sub>m</sub>([G,p]) = F<sub>m</sub>(G). Put M = 0.027. The free clock K<sub>0</sub> = R<sub>1</sub> + R<sub>3</sub> acts on J<sub>q</sub> with frequency log q. Page 14 gives absolute convergence also with this logarithmic weight.')
equation(r'L_1=2\sum_{q>1}\lambda_q\log q,\qquad \Vert[K_0,G]\Vert\leq L_1<\infty.',16.8)
p('The first derivative is i[G,p]. The second derivative has norm at most 2L<sub>1</sub>+4M² by the two commutators, since p commutes with the free clock. This gives a norm estimate for any nonzero internal duration t.')
equation(r'\left\Vert\frac{F_m(\alpha_t(p)-p)}{itN}-\frac{F_m(G)}{N}\right\Vert\leq\frac{|t|}{N}(L_1+2M^2).',17)
note('Where extra operational input enters','The bound controls absolute error. A fixed time resolution need not retain a fixed fraction of an arbitrarily weak signal. Coherent subtraction of histories, implementation of a normalized contraction and access to the full matched comparison all require justification. No uniform ATG price or autonomous switching protocol follows here.',True)
end([('Full pulse cap',response(10)),('Summability',front(9)),('Internal time',write(2)),('Orders of measurement',rec(3))])


begin(19,'Interpretation   /   Which position information?','A lower bound along each line','The denominator in the result is the mismatch of the same bit on the same axis. This makes the conditional lower bound stable even when the weaker axis carries very little variance.')
p('With the averaged 64-cell construction in the original product preparation, for each i and j we have')
equation(r'p_{i,j}(a)\geq 2.5\times10^{-8} D_j(B_i,a).',20)
equation(r'\liminf_{L\to\infty}\frac{1}{L}\int_0^L p_{i,j}(a)\,da\ \geq\ 5\times10^{-8} d_j(B_i).',18)
p('Both inequalities hold for any fixed probability mixture over i if the same weights are used on the two sides. The second follows by averaging the first. Refining the rational cutoff or the matched bins preserves these estimates once doubling and the indicated controls are retained.')
heading('What can be learned about an individual arrow?')
p('As m increases, the filtered exchange differs in norm from its restricted doubling term by at most ε<sub>m</sub>. That term is independent of the subdivision. Even a single partner thus gives the ordered correlation on page 12 in the limit, with the restricted mass m<sub>+</sub> in place of its full counterpart. With an average, first reconstruct the crossed operator by the linear identity on page 11.')
p('If a finer source event E lies inside P<sub>2</sub>, then W<sub>2</sub>E has source E. The same two-test argument applies if one can attach the target selector to the crossed transition and translate them together. This is a further specification of the available controlled operations.')
note('Two distinct limits','A fixed share of d<sub>j</sub> can tend to zero in absolute terms when a second cut is generated by an increasingly rare cell. Nothing here requires a positive share of the full variance on both axes. A uniform estimate for every real position threshold would also need a new argument.',True)
p('The two cuts are named and act on the same inputs throughout. The result does not calibrate a physical spatial radius, a common length scale or the energy in a Bekenstein bound.')
end([('Rare cell',response(16)),('Fixed observations',response(18)),('Physical radius',bound(3)),('Independent calibration',cut(3))])


begin(20,'Testing the obstruction   /   Grant all the old marks','What if every old power is available?','Give the observer all single-arm shifts by integer powers of b = 3/2, on every arm, as well as all the joint exchanges. There is a common example in which none of the old single-arm shifts on the third record sees its v variance.')
p('Replace the region E on page 5 by the following smaller one. Require squarefreeness everywhere and impose three particular valuations.')
equation(r'E_*=\{1/4<x\leq1/3,\ v_2(y)=v_3(y)=1,\ v_{13}(y)=0,\ v_p(y)\leq1\ \forall p\}.',15.4)
p('The window requires divisibility by 6 here. Multiplication by b takes the real coordinate into the shell requiring 2, but removes its only factor of 2. Division by b takes it below 1/3 and removes its only factor of 3. Larger powers in either direction require a square denominator. Thus even direct compressed shifts by those powers vanish on this region in both orientations.')
equation(r'F_*=(13/6)E_*,\qquad 13/24<x^\prime\leq13/18.',17.4)
p('The image has neither a factor of 2 nor a factor of 3. It stays squarefree because the input had no factor of 13. It too admits no nontrivial b power. Every square multiplier is silent on both regions by page 5. The 13/6 arrow only identifies the equal-trace matrix corners in the proof.')
heading('The lost fraction remains strictly positive')
equation(r'c_*=\frac{1}{4}\frac{2}{9}\frac{12}{13}\prod_{p\geq5,\ p\ne13}(1-p^{-2})=\frac{13}{28\pi^2},\quad \psi(E_*)=\frac{c_*\log(4/3)}{Z}.',16.4)
p('Repeat the swap of page 6 with weights 13/19 and 6/19, using a local oscillator of ratio 6/13. Every nonidentity third-arm b power remains on u. Its two tests on v both vanish, while')
equation(r'd_v(B_3)=\frac{6}{19}\psi(E_*)>0.004412,\qquad \frac{d_v(B_3)}{\mathrm{Var}_\psi(B_3)}>0.02168.',17)
note('A remaining possibility','Could one use a different single-arm label, chosen after learning all of these histories? The next page applies a family of symmetries to this very example.',True)
end([('Old preparations',write(2)),('Matrix units',response(16)),('Local modes',detect(8))])


begin(21,'Testing the obstruction   /   Every other rational label','No choice of a new label fixes it','In the placement of page 20 use a separate v channel for the entire first arm and keep the second on u. The third record and its measured position variance are unchanged. Hold the same cut actions fixed throughout.')
p('Fix any rational q outside the powers of b. Choose an integer valuation sum l that vanishes on b and has l(q) ≠ 0. If a prime p ≥ 5 occurs in q, take its valuation. Otherwise take the sum of the 2 and 3 valuations. Failure of both choices would mean q was a power of b.')
heading('A phase tailored to the label after the data are fixed')
p('Use the three quadratic characters on leading unit digits at 5,7,11. Some nonempty product χ takes value +1 on both q and b. These are two homogeneous equations on three binary exponents. Any nonempty product remains fair on the arithmetic window by independence of the unit digits.')
equation(r'H_q=\exp\left(\frac{i\pi\sum_i l(y_i)}{l(q)}\right),\quad S=\prod_i\chi(y_i),\quad U_q=\frac{1+S}{2}+H_q\frac{1-S}{2}.',16)
p('In the arithmetic algebra the diagonal unitary U<sub>q</sub> fixes all positions, old powers and every joint exchange in any internal ordering. It preserves the state. Composing the old placement with this conjugation leaves all their cut histories unchanged. On a single third-arm q step the phase H<sub>q</sub> changes sign while S stays fixed.')
equation(r'U_q w_q^{(3)}U_q^*=w_q^{(3)}S.',18.4)
p('The new v vacuum slice vanishes because the independent first-arm sign has mean zero. The old slice was nonzero. Compress both ends to x ≤ 1/4 on arm three. This is a u projection outside the swapped block. The compressed shift lives on u and is nonzero by taking a sufficiently small real shell and sufficiently divisible finite input.')
note('Quantifiers in the conclusion','At these same observed data every old power on arm three is silent along v. For each other proposed label there exists a second placement with a different v weight and identical data. The second placement may depend on the proposed label. The result concerns the identification of individual transitions, leaving joint neutral observables available.')
end([('Original sign test',response(13)),('Quadratures',response(14)),('Independent channels',detect(20))])


begin(22,'Interpretation   /   A different real threshold','A limit on the unscaled exchange','For the bit x ≤ 3/4 there are placements in which every bounded-height pulse step misses the moving part. The infinite tail is too weak to give a uniform fraction by a direct comparison of the raw pulse.')
p('On the tracial second arm, take an integer H ≥ 2. Exclude finite divisibility by all primes at most H on the open upper half. Since the top shell imposes no finite restriction,')
equation(r'D_H=\{x>1/2,\ v_p(y)=0\ (p\leq H)\},\qquad \tau(D_H)=\frac{1}{2V}\prod_{p\leq H}(1-1/p)\geq\frac{1}{2VH}.',15.5)
p('The last inequality follows by including all integers 2 through H in the product. A rational multiplier with numerator and denominator at most H needs a forbidden divisor unless integral. Any integer above one overshoots the window. This excludes inverse moves as well, including the corresponding squares.')
p('Split D<sub>H</sub> at 3/4 into two equal-trace pieces and use matrix units in the finite factor. As on page 6, transfer that index to an independent v qubit, now tracial. Keep the other arms on u. For B = 1{x ≤ 3/4}, one obtains d<sub>v</sub>(B) = τ(D<sub>H</sub>)/4. The entire truncated pulse and free clock stay on u.')
equation(r'\Lambda_H=2\sum_{a>H}\ \sum_{d<a,\ (a,d)=1}\lambda_{a/d}\ \leq\ \frac{1}{V^3H^2}.',17)
p('For a v displacement the norm of the difference of G and its translate is at most 2Λ<sub>H</sub>. The analogous bound for the pulse unitary at fixed internal time t is 2|t|Λ<sub>H</sub> by bounded perturbation. In particular,')
equation(r'\frac{\Vert(G^\prime-G)\Omega\Vert^2}{d_v(B)}\leq\frac{4\Lambda_H^2}{d_v(B)}\leq\frac{32}{V^5H^3}\ \longrightarrow\ 0.',17.5)
note('Scope','The placements vary with H. This excludes a universal raw-pulse estimate for this event. It leaves open a detector using a different transition for each cell, or a protocol that rescales or repeats the weak tail at a price.',True)
end([('Upper shell',response(16)),('Tail estimates',front(9)),('Alternative measurements',response(19))])


begin(23,'Verification   /   Analytic bounds and finite matrices','Checks on the calculation','The supplied script separates arithmetic enclosures from finite matrix experiments. The matrix examples test the probability identities independently of the arithmetic window integrals.')
heading('Arithmetic computations')
p('The shared integration routine subdivides the window through shell 64, rounds each endpoint integral outwards and bounds the remaining tail. The two special regions also use Machin’s formula for π with alternating rational bounds. All threshold comparisons are made before decimal formatting.')
p('The unit character checks run through numerator 100. The real bin test enumerates reduced fractions through numerator 159. The proofs on pages 14 and 21 cover all labels. The coefficient and time estimates use the original coupling and the earlier bound on the sum of the exchange coefficients.')
heading('A finite experiment with two fresh partners')
p('Use the four labels 1/4, 1/2, 3/4, 1 on ordinary arms and their squares on the third, with inverse-position or uniform probabilities as appropriate. If an ordinary shift has matrix S, the third arm uses its transpose. This multiplies squared labels by 1/q². Assign each label the cube of the fraction of allowed ordinary starts, then normalize the retained coefficients by their sum.')
p('Compare the target with a unitary conjugate and evaluate the two success effects directly. The first row has both 3/2 and 2 in the bin. The second isolates doubling. These rows use the tracial target and the original partners with the averaged operation.')
rows=[r for r in data('experiment') if r['operation']=='averaged' and r['arithmetic_target']=='0' and r['ready']=='0']
table([('Cells','Full success','Retained pairs','Doubling floor')]+
      [(r['bins'],*(f"{float(r[k]):.9f}" for k in ('full','paired_terms','doubling_floor'))) for r in rows],
      [77,141,138,U-356],row=23)
p('All 16 combinations of bin count, match, target law and partner preparation pass. Two further models test the small direct norm on page 8 and the two-return failure on page 10.')
note('Interpretation','The finite unitaries test the algebraic inequalities. They are not half-sided modular translations. The arithmetic constants come from the window calculations and the analytic estimates.')
end([('Arithmetic integrals',front(9)),('Previous finite model',response(20)),('Phase convention',write(2))])


begin(24,'Conclusion   /   What arithmetic dynamics supply','The missing comparison','With the original positions, pulse, cuts and earlier single-arm preparations, individual coherent transitions need not be identifiable with a fixed share of the directional position signal.')
table([('Available data or operation','Implication','Pages'),
       ('Positions and joint histories','An internal phase hides the response','3–4'),
       ('All old powers on single arms','A fixed positive share can escape them','20–21'),
       ('Direct tests on the initial state','Even normalized arrows can be weak','7–8'),
       ('Forward and return comparison','At least 1/16 of the source mismatch','9'),
       ('A specified full factor match','Recover the ordered correlation','11–12'),
       ('Two fresh partners and 64 cells','A fixed fraction on each named axis','13–19'),
       ('A general real threshold','No universal raw-pulse estimate','22')],[209,237,U-446],right=[2],row=23)
heading('What distinguishes the successful experiment')
p('The two endpoints of a single transition share a source projector. Comparing both the outward path and its return transfers the change of this projector into a probability. The partner carries the other rational degrees required by the exchange. Moving only the target makes the correlation observable without an absolute phase standard.')
p('Equality of the arithmetic states provides a natural possible match. Once its fixed algebra is specified the conditional expectation is unique. The pulse histories alone leave its action on the coherent operators undetermined. An observer may choose to test the correlation, but predicting its value from the original observations requires a physical relation between the copies.')
note('Next question','Can the original arithmetic preparation and joint pulse histories determine the replicated inclusion on off-diagonal operators, including the match between the square arm of one copy and an ordinary arm of another, at controlled arithmetic cost?')
p('A solution would have to distinguish the realizations on page 21, or give an invariant alternative using only joint observations. Even then, the measured directional fraction and the absolute size of the weaker direction would remain separate questions.')
end([('Original problem',response(21)),('Replica inclusions',inc(12)),('Measurement closure',repl(9)),('Null information',bound(2))])
c.save()
with fitz.open(tmp/'body.pdf') as pdf:
    for pg,rect,data in formulas:
        with fitz.open(stream=data,filetype='pdf') as src:
            pdf[pg].show_pdf_page(rect,src,0)
    pdf.save('coherent-cuts.pdf',garbage=4,deflate=True,use_objstms=1)
with fitz.open('coherent-cuts.pdf') as pdf:
    for pg in pdf:
        assert len(pg.get_links())>=3 and '\ufffd' not in pg.get_text()
        assert all(ch[1] for span in pg.get_texttrace() for ch in span['chars']),pg.number+1
scratch.cleanup()
