from pathlib import Path
from math import log10
import csv, tempfile
scratch=tempfile.TemporaryDirectory(prefix='atg-coincidence-')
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
c.setTitle("Can matter define separation?")
c.setAuthor("Adelic ATG · black hole information")
c.setSubject('Arithmetic transfer, modular delay and the geometry of the reversible comparison')
M=48; R=W-M; U=R-M
ink='#142D42'; teal='#096B63'; orange='#97411F'; grey='#435E70';line='#C9DAD9';pale='#EDF6F4';faint='#F5F7F9';light='#F9EFE8'
formulas=[]
revision='c1584810c54f1d7f346bc8bc9114461032503a98'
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
    text(R,36,'COINCIDENCE    /   %02d  OF  18'%i,'SB',8.1,grey,'right')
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
    text(M,807,'Adelic ATG   /   Can matter define separation?','Sans',8.1,grey)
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

begin(1,'Result    /    Adelic matter and separation','Can matter define separation?',
      'Two nonzero preparations can be separated by a comparison built from the arithmetic exchange. Ordinary silence of the exchange itself is too strong. Physical separation remains an additional identification.')
note('The question without a position coordinate',
     'Choose a family of comparisons and their reverses. Say that a pair is separated if no finite sequence has a transition amplitude from one preparation to the other, including the empty sequence. This is a test of what the comparisons can connect. It uses no spatial labels.')
heading('Two outcomes on the continuous scalar sector')
p('With two rational steps, 3/2 and 4/3, the algebra of the tested comparisons has a sharp alternative. For the monotone spectral readings on pages 7-9, a single nonconstant response to the arithmetic attenuation allows every nonzero pair to be connected. If even one nonzero pair stays separated, both readings must give the reversible steps up to scale.')
p('In that case the joint spectral representation of those steps gives a measurable line. For every separated pair the earlier arithmetic overlap vanishes at every rational modular frequency. Writing the two profiles in the resulting coordinate as <i>g</i> and <i>h</i>, this means')
equation(r'S_r=\int_{\mathbb{R}} e^{-i\kappa_r z}\overline{h(z)}g(z)\,dz=0,\qquad'
         r'\kappa_r=\frac{\log r}{2\pi},\quad r\in\mathbb{Q}_{>0}.',16.5)
table([('Test','Finding','Pages'),
       ('Original marked step','The source loss survives the contact','2-3'),
       ('Silence over a delay interval','Only a zero input passes all labels','4-6'),
       ('Finite repeated comparisons','Either a support algebra or full mixing','7-10'),
       ('Reversible part of the contact','A signed integral and a finite experiment','11-12'),
       ('Resolution and stability','Two ratios suffice, precision is costly','13-15'),
       ('Independent physical position','A common phase still changes the answer','16-18')],
      [183,257,U-440],right=[2],row=23)
note('Scope',
     'A comparison at fixed modular origin is an experimental choice. Being insensitive to every finite sequence is stronger than absence of a signal at one instant. The arithmetic rules do not require matter to select these comparisons as its physical tests of coincidence.',True)
end([('Previous question',mutual(18)),('Arithmetic interaction',front(2)),('Polar shift',mark(3)),('Continuous packets',mark(21))])


begin(2,'Microscopic input    /    Keep the original interaction','One transition of the actual exchange',
      'Extract one tag from the three-arm pulse using the initial product state. A tag here is an orthogonal record of a rational step on the other two arms.')
p('Use the real arithmetic window coordinate <i>x</i> in (0,1] and the integral finite adèle <i>y</i>. Write <i>L</i><sub>m</sub> for the least common multiple through <i>m</i>. At <i>m</i> = floor(1/<i>x</i>) require <i>y</i> divisible by <i>L</i><sub>m</sub>. Its normalized trace τ and state ψ use densities 1/<i>V</i> and 1/(<i>Zx</i>) against the Haar product. Only the identity coefficient contributes.')
p('For each positive rational <i>q</i> let <i>w</i><sub>q</sub> be the compressed dilation, <i>P</i><sub>q</sub> its source and <i>h</i><sub>q</sub>, μ<sub>q</sub> its trace and state source masses. In the state Hilbert space the normalized vectors below are orthonormal. Denote projection onto their closed span by <i>E</i>.')
equation(r'e_q=w_q\Omega_\psi/\sqrt{\mu_q},\qquad B_r=Ew_r E,\qquad'
         r'B_r e_q=b(r,q)e_{rq},\qquad b(r,q)=\frac{\psi(P_q P_{rq})}{\sqrt{\mu_q\mu_{rq}}}.',15.4)
p('This uses the survival of both endpoints in a product. Any finite set of marks has positive common source. Its real coordinate can be sufficiently small, and a common finite multiple suffices for the finite component. Thus every weight is strictly positive and at most one.')
heading('Take a matrix element on the other two arms')
equation(r'G=\sum_{r>1}\lambda_r(J_r+J_r^*),\qquad J_r=w_r\otimes w_r\otimes w_{1/r^2},'
         r'\quad\lambda_r=h_r^2 h_{r^2}.',15.6)
p('With the established product ψ, τ, ψ let the last two slots start in their state vector, labelled 0. Select as the other tag the normalized vector obtained by their forward step at <i>r</i> &gt; 1. Its squared norm before normalization is <i>h</i><sub>r</sub>μ<sub>r²</sub>/<i>r</i>². Orthogonality leaves just one harmonic. In tag order 0, <i>r</i> the compression of <i>G</i> is')
equation(r'H_r(v,w)=\gamma_r(B_r^*w,B_r v),\qquad'
         r'\gamma_r=\lambda_r\sqrt{h_r\mu_{r^2}}/r.',16)
p('Both diagonal blocks vanish. The first derivative of the full pulse between these tags is exactly −<i>i</i> times its corresponding block. Finite-support entries are correlations of the original arrows. Evolution generated by the compressed matrix requires separate control. It is not generally the compression of the evolved pulse.')
end([('Window',em(4)),('Compressed multiplication',mark(3)),('Weights and arms',front(2)),('Earlier experiment',mutual(13))])


begin(3,'Limit    /    The scalar packet space','Separate the shift from its attenuation',
      'Use modular frequency k = log(q)/(2π). At this stage k is a frequency of the measured clock. We do not use a spatial variable or translations generated by two cuts.')
p('For a continuous compact profile <i>f</i> form a packet with coefficients <i>a</i><sub>n</sub>(<i>q</i>)<i>f</i>(κ<sub>q</sub>). We use the following two established nonnegative weights. Their squared measures on <i>k</i> converge locally to Lebesgue measure.')
heading('Two preparations already in the program')
p('<b>Height.</b> For reduced <i>q</i> = <i>a/b</i> with max(<i>a</i>,<i>b</i>) ≤ <i>L</i>, omit 1 and take the squared weight max(<i>q</i>,1/<i>q</i>)/(2π<i>m</i><sub>L</sub>), where <i>m</i><sub>L</sub> counts the labels above one. The count grows quadratically.')
p('<b>Heat.</b> Let the prime exponents be independent differences of two Poisson counts, each of mean <i>s</i>μ<sub>p</sub>. For the resulting rational <i>Q</i><sub>s</sub> multiply its probability masses by √(2πσ²<i>s</i>)/(2π), where σ² = 2Σ μ<sub>p</sub>(log <i>p</i>)². This gives the squared weights as <i>s</i> increases. Both preparations have inversion symmetry.')
heading('What the packet matrix elements converge to')
equation(r'\nu_{r,n}=\sum_q a_n(q)a_n(rq)b(r,q)\,\delta_{\kappa_q},\qquad'
         r'\nu_{r,n}\ \longrightarrow\ \beta_r(k)\,dk.',15.7)
p('The convergence is along a common subsequence for all rational labels. The earlier positive compression theorem gives the following form on complex scalar profiles. All results below hold for every such limit.')
equation(r'T_r=V_{\kappa_r}M_{\beta_r},\qquad (V_a f)(k)=f(k-a),\qquad'
         r'0<\beta_r(k)\leq1\quad\mathrm{a.e.}',16.5)
p('Here <i>M</i> denotes multiplication. The density is bounded below on each compact frequency band. This follows from the common-source estimate, with a positive fraction of admissible labels left at each fixed ratio. For height packets, restricting the input height by the height of <i>r</i> suffices. For heat packets, the unweighted shifts converge coherently.')
note('Relation to the earlier overlap',
     'We apply this matrix to the spectral profiles used in the overlap test. If starting from a current wave, the earlier conversion to a smear profile must still be made. Existence of a scalar packet limit does not establish that every physical preparation occupies that sector.')
end([('Height law',em(5)),('Heat law',mark(12)),('Real transport',mark(13)),('Positive compression',mark(21)),('Overlap',mutual(7))])

c.save()
with fitz.open(tmp/'body.pdf') as pdf:
    for pg,rect,data in formulas:
        with fitz.open(stream=data,filetype='pdf') as src:
            pdf[pg].show_pdf_page(rect,src,0)
    pdf.save('coincidence.pdf',garbage=4,deflate=True,use_objstms=1)
with fitz.open('coincidence.pdf') as pdf:
    for pg in pdf:
        assert len(pg.get_links())>=3 and '\ufffd' not in pg.get_text()
        assert all(ch[1] for span in pg.get_texttrace() for ch in span['chars']),pg.number+1
scratch.cleanup()
