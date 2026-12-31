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
p('No translated copy is used in these definitions. For the previously placed three-arm exchange, the inclusion of <i>N</i> in the observed algebra is proper and standard. The two modular clocks recover a positive translation with the new separation as unit. Both original sending channels give nonzero contrast before that translation and zero after a unit step.')
heading('What is calibrated?')
table([('Question','Result','Pages'),
       ('Can the apparatus supply a cut?','Yes, on its observed sector','2-4'),
       ('What does its energy measure?','A comparison by algebra inclusion','5-7'),
       ('Can a single binary probe suffice?','Exact recovery for the current pulse','8-13'),
       ('Does localization fix the marked motion?','There is a residual phase freedom','14-15'),
       ('What would remove this freedom?','A rigid displacement of the same pulse','16'),
       ('Can finite statistics certify the cut?','Instability under small timing errors','17-18')],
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
p('The interval embedding places this entire algebra inside <i>M</i> and in the commutant of some later half-line. Its endpoint is used to prove existence. Neither that endpoint nor the translation moving it is used to define the two algebras on page 1.')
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
