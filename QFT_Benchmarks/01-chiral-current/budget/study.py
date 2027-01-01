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
c.setTitle("A chiral pulse on a fixed budget")
c.setAuthor("Adelic ATG · QFT benchmarks")
c.setSubject('A finite arithmetic preparation, simulated counts and two information limits')
M=48; R=W-M; U=R-M
ink='#142D42'; teal='#096B63'; orange='#97411F'; grey='#435E70';line='#C9DAD9';pale='#EDF6F4';faint='#F5F7F9';light='#F9EFE8'
formulas=[]
revision='b72e54c3a443d5e25207bab875a4fa34768f6646'
url='https://github.com/johnjanik/Adelic_ATG/blob/'+revision+'/'
def note_link(name,page_num):
    if name in ('measured','emergence','bekenstein','growth','modular','marking','inclusions','replicas','preparation','compatibility'):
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
    text(M,36,'ADELIC  ATG     /     QFT BENCHMARKS     /     01.B','SB',8.1,teal)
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
    text(M,807,'Adelic ATG   /   A chiral pulse on a fixed budget','Sans',8.1,grey)
    text(R,807,'Data   '+revision[:7],'Mono',8.1,grey,'right')
    c.linkURL('https://github.com/johnjanik/Adelic_ATG/tree/'+revision,(R-104,H-812,R,H-797),relative=0)
    c.showPage()

def data(filename):
    with open(filename+'.csv',encoding='utf8') as fd:
        return list(csv.DictReader(fd))


import math

root=url+'QFT_Benchmarks/01-chiral-current/'
file=lambda name:root+'budget/'+name
original=lambda n:root+'chiral-current.pdf#page='+str(n)
reg='https://github.com/johnjanik/Adelic_ATG/commit/807171c8d4706755bb731d197b89e2df6e494be0'
sweep=data('sweep')
shots=[r for r in sweep if r['case']=='shot_power']
def chart():
    global y
    x0=M+43
    x1=R-61
    level=lambda v:y+15+math.log(25/v)/math.log(25/.25)*132
    px=lambda j:x0+(x1-x0)*j/6
    for v in (20,10,5,2,1,.5,.25):
        yy=level(v)
        segment(x0,yy,x1,yy,ink if v==5 else line,1 if v==5 else .45)
        text(x0-8,yy+3,f"{v:g}%",'Sans',8.2,grey,'right')
    text(x1+7,level(5)+2.8,'Limit','SB',8,grey)
    for key,title,color in [('worst_pct','Worst',orange),('median_pct','Median',teal)]:
        values=[level(float(r[key])) for r in shots]
        for j,a in enumerate(values):
            if j:segment(px(j-1),values[j-1],px(j),a,color,1.55)
            c.setFillColor(HexColor(color))
            c.circle(px(j),H-a,3.85 if j==4 else 2.25,fill=1,stroke=0)
        text(x1+7,values[-1]+3,title,'SB',8.2,color)
    for j,r in enumerate(shots):
        text(px(j),y+161,r['setting'],'SB' if j==4 else 'Sans',9,teal if j==4 else grey,'center')
    text((x0+x1)/2,y+178,'Power of two in the shot count per quadrature and label','Sans',8.6,grey,'center')
    y+=193


begin(1,'Finite preparation   /   Findings','A chiral pulse on a fixed budget',
      'Can the arithmetic receiver still locate energy when each observation is a bit and every rejected preparation counts against the budget?')
p('<b>All 320 simulated reconstructions met the original 5% tolerance.</b> For 20 new pulses, each measured 16 times, the median weighted error was 0.611% and the largest was 1.263%. Only 24 runs matched the first study’s 0.382624% score. That score described a single pulse supplied through exact Gaussian moments.')
heading('How the result changes with the number of measurements')
chart()
p('Each point summarizes 320 separate reconstructions at that allowance. The vertical scale is logarithmic. Larger dots mark the preselected experiment at 262,144 shots. Even 16,384 shots passed on this sample, by a margin of just 0.017 percentage point in the worst run.',size=11.7,lead=15.5)
table([['One reconstruction at the primary setting','Allowance'],
       ['Raw arithmetic records, including unsuccessful filters','2,234,725,171,200'],
       ['Accepted binary measurements across 288 frequencies','150,994,944'],
       ['Data delivered to the reader','576 counts of 19 bits']], [325,U-325])
note('What this establishes','A controlled preparation can meet the tolerance on a smooth family. It uses an assigned phase reference, replicated operations and a calculated vacuum. The trace and modular clock also allow a readout that loses the pulse location. The arithmetic principles alone give no such accuracy guarantee.')
end([('Locked design',reg),('Results',file('results.txt')),('All scores',file('runs.csv')),('Original test',original(1)),('Phase control',file('PHASE.md'))])


begin(2,'Experimental design   /   Information boundary','What the reader gets to see',
      'The energy target, cut locations and entropy routine are unchanged. The source now sends finite counts through a new instrument.')
heading('One target and two accuracy questions')
p('Let f be a real coherent pulse on the positive light ray. In the chosen chiral representation the right half-line relative entropy satisfies the curvature identity below. We grade its estimate against the spatial derivative of the independently supplied source.')
equation(r'D^{\prime\prime}(a)=2\pi\,{\cal E}(a),\qquad {\cal E}(a)=\pi|f^{\prime}(a)|^2.')
p('Take 401 cuts at a = exp(ih) with integer i from −200 to 200 and h = 0.025. On the 399 interior cuts give each point half the distance between its neighbors. Negative estimates remain in the score.')
equation(r'L=\frac{\sum_i h_i|\widehat{\cal E}_i-{\cal E}(a_i)|}{\sum_i h_i{\cal E}(a_i)},\qquad h_i=a_i\sinh h.')
p('The locked criterion required L below 5% in at least 95% of runs and in at least 14 of 16 for every source. Exhaustion fails. We also compare with the earlier single score and with the original ideal calculation on each new pulse. Those comparisons measure the precision lost to the budget.')
heading('Which data are hidden?')
p('<b>Source.</b> Twenty new pairs of signed Gaussians in log position use the ranges fixed in the protocol. The reader designer knew the family and piloted the earlier published pulse. The source file digest, algorithm, reserve and seeds were committed before opening the new parameters.')
p('<b>Interface.</b> The source controller can program the spectral samples of f. It supplies fresh arithmetic records per setting and reports a count of positive outcomes for each quadrature, or failure. Every run is graded separately. The decoder receives neither the program nor the herald counts.')
p('<b>Reader.</b> All cuts use one spectral estimate. A supplied vacuum table and 64 translated probes give Gaussian relative entropy. The reference profile first enters at grading. The saved counts can be decoded in a directory with no source code for the pulses.')
note('Physical scope','This simulates the binomial laws of a controlled source. Direct access to an unknown field, a physical implementation of all local algebras and a derivation of the calibration from finite counts each require further work.',True)
end([('Experiment',file('PROTOCOL.md')),('Sources',file('holdout.py')),('Reader',file('readout.py')),('Original receiver',root+'receiver.py'),('Grading',file('grade.py'))])


begin(3,'Arithmetic preparation   /   Modular frequencies','Building a large ratio out of small ones',
      'The earlier vacuum grid nearly reaches 2 to the power 2,048. Waiting for a literal arrow at each ratio would make the rarest domains prohibitively small.')
heading('Two finite filters')
p('In the arithmetic window the law is dx dy divided by Zx. Here y has finite Haar measure normalized on the integral adèles and is divisible by the least common multiple of 1 through floor(1/x). The normalization Z is about 0.96857439. For a dilation by r the image of its allowed source E has mass ψ(E)/r. Each row below gives a source and its disjoint image.')
table([['Ratio r','Source x','Source y','Image x','Image y'],
       ['2','(3/8, 1/2]','even','(3/4, 1]','4 divides y'],
       ['u/16','(1/2, 33/64]','16 divides y','(u/32, 33u/1024]','u divides y']], [70,112,101,125,U-408],right=[])
p('Here u runs through the odd integers 17 to 31. Filter the union without recording which endpoint occurred. The arrow and the two endpoint projections give a two-level matrix algebra. Its restricted state has probabilities (r, 1)/(1+r). The two filter success rates are')
equation(r'p_2=\frac{3\log(4/3)}{4Z}>0.22,\qquad p_r=\frac{(1+1/r)\log(33/32)}{16 Z}>0.003\quad(r=u/16).',14)
heading('Match equal ranks within weight classes')
p('For octave j from 1 to 35 take 6j conditioned doublers and one small ratio. A string with k ones on the doublers and low bit 0 is paired with a string of weight k+j and low bit 1 at the same lexicographic rank. Select only the band below. The inequality follows from symmetry and unimodality.')
equation(r'3j\leq 2k<5j,\qquad \binom{6j}{k}\leq \binom{6j}{k+j},\qquad Q=2^j r.')
p('Each matched source has Q times its partner’s probability. A permutation puts the matched subspace in pair and endpoint coordinates. Discarding the pair index preserves the same conditional qubit for every rank. At j = 0 use the small ratio alone.')
note('What is reproduced','The product transition has modular phase Q to the power −it. This reproduces the frequency and thermal weights needed for the response. Its spatial support and its algebra of local observables need not agree with those of a single arrow.',True)
end([('Arithmetic state',note_link('measured',3)),('Rare domains',original(5)),('Supply calculation',file('check_supply.py')),('Experiment',file('experiment.py'))])


begin(4,'Resources   /   Counting all attempts','How much preparation is enough?',
      'A fixed reserve turns postselection into a falsifiable part of the experiment. If any pool falls short, the entire reconstruction fails.')
heading('A uniform match probability')
p('The doubling weight has mean 2j and variance 4j/3. Outside the pairing band its deviation is at least j/2. Chebyshev gives band mass at least 1 − 16/(3j), hence at least 1/3 for j ≥ 8. Direct sums for j = 1 through 7 give a minimum of 80/243. The small ratio supplies bit 0 with probability above 1/2. Thus the source side alone has probability above 0.16.')
heading('A reserve for each of 576 settings')
p('Use N = 262,144. In each row, keep the first required successes and fail on exhaustion. Skip doubling for j = 0. The last row uses the gate on page 5.')
table([['Stage','Trials / N','Mean / N at least','Need / N'],
       ['Small ratio filter','6,400','19.2','16'],
       ['Doubling filter','480j','105.6j','96j'],
       ['Endpoint matching','16','2.56','2'],
       ['Successful rotation','2','1.125','1']],[171,103,134,U-408])
p('For a binomial count of mean μ with target m, the lower tail has exponent at least (μ − m)²/(2μ). Even the smallest exponent here is N/144. Sum the bounds conditional on reaching each stage. For the primary run the probability of a shortage anywhere is at most')
equation(r'2304\,e^{-N/144}<10^{-787},\qquad B=16 N\sum_{j=0}^{35}(6400+480j)=2\,234\,725\,171\,200.')
p('B counts raw arithmetic records per pulse. We sample binomial counts. The smallest observed final surplus was 31,209 successes.')
note('Local height and shared control','The filters use ten binary places in x, finite divisibility tests and marked ratios of height at most log₂ 31. A basis permutation on M = 6j+1 ≤ 211 qubits has height zero within one labeled site. Across separate sites its expansion uses at most 2 to the power M product matrix units, or M bits of common amplitude index per permutation. This is a rank bound. Storage, circuit complexity and ambient access to the arrows remain separate costs.',True)
end([('Supply checks',file('supply.txt')),('Exact counts',file('check_supply.py')),('ATG locality',note_link('inclusions',2)),('Measured height',note_link('measured',6))])


begin(5,'Instrument   /   Dyadic dilation','From a thermal qubit to two counts',
      'The matched endpoint state is diagonal with weights Q and 1, divided by Q + 1. A coherent rotation turns the supplied spectral displacement into two measurable contrasts.')
p('Write k = log(Q)/(2π), let w be the width of its logarithmic bin in the same units, and set s = tanh(πk). For the usual Pauli matrices, X and Y divided by √s have variance 1/s and expected commutator 2i. This matches the thermal normalization of one fluctuation mode. Write F for the positive-phase Fourier transform of f in log position.')
equation(r'\alpha=\sqrt{wk}\,F(k),\qquad b=\alpha/\sqrt{s},\qquad \theta=|b|,\qquad v=\mathrm{round}_{18}\!\left(\frac{3\tan\theta}{4\theta}\,b\right).')
p('Round each component with the continuous convention at zero. Before rounding, the conditional rotation is the exponential of i times the linear combination of X and Y with coefficients Re b and Im b. The Gaussian envelope gives θ below 0.587 throughout the box. The largest observed angle was 0.29142.')
equation(r'K=\frac{3}{4}I+i(\mathrm{Re}\,v\, X+\mathrm{Im}\,v\, Y),\quad K^*K=p I,\quad p=\frac{9}{16}+|v|^2<1.')
heading('An exact completion with four flag qubits')
p('Set H = 262,144, A = 3H/4 and x + iy = Hv. Write the nonnegative integer defect H² − A² − x² − y² as a sum of four integer squares. On four fresh zero flags use anticommuting generators Γ with Z on preceding flags and X at the indicated flag.')
equation(r'U=\frac{A I+i[(x X+y Y)\otimes I+Z\otimes\sum_{\ell=1}^4 t_\ell\Gamma_\ell]}{H},\qquad \sum_\ell t_\ell^2=H^2-A^2-x^2-y^2.',14)
p('Anticommutation gives unitarity. The all-zero flag block is K. In real coordinates the amplitude height is at most 18 and the data versus grouped flags rank is two for positive defect. All 5,760 defects have verified witnesses. The check also expands 1,000 full matrices using integer arithmetic.')
heading('Invert on the small-angle branch')
p('On separate accepted copies read Y and −X with binary projectors of height one. Their means give the complex number below. Use empirical contrasts for z, with a zero estimate at zero. The ideal radius divided by s is sin(2θ). No primary reading hit the safety clamp.')
equation(r'z=\frac{3sv}{2p},\qquad \widehat\alpha=\frac{\sqrt{s}}{2}\arcsin\!\left(\min\{|z|/s,0.99\}\right)\frac{z}{|z|}.')
end([('Dyadic witnesses',file('gates.txt')),('Gate verification',file('check_gates.py')),('Source and inversion',file('experiment.py')),('Current construction',note_link('emergence',1))])


begin(6,'Numerical results   /   Predeclared comparisons','Which part of the accuracy survives?',
      'There are twenty independent source draws. Repeated counts measure noise for each draw. They do not enlarge the sample to 320 different pulse shapes.')
heading('A common estimate at every cut')
p('For each of the 64 Laguerre probes use its transform G and the same estimated amplitudes at every cut. Store the response and phase tables with 44 fractional bits and round m to 30. The sum uses 36 octaves of eight bins each.')
equation(r'm_G(a)=2\,\mathrm{Im}\sum_{k}\overline{\widehat{\alpha}_k}\,\sqrt{w_k k}\,G(k)\,e^{ik\log a}.')
p('The ordered vacuum covariance still uses 2,048 octaves, computed once and rounded to 44 fractional bits from the original model. The decoder applies the original Gaussian entropy routine with its prescribed relative noise of one part in a billion, then differences in physical a. All further numerical work uses double precision.')
heading('What more shots buy')
rows=[['Shots per setting','Median','95th percentile','Worst','Below 5%']]
for r in shots:
    rows.append([f"{2**int(r['setting']):,}"]+[f"{float(r[t]):.3f}%" for t in ('median_pct','p95_pct','worst_pct')]+[r['under5']+'/320'])
table(rows,[128,84,110,80,U-402],row=20)
p('The original ideal reader’s median was 0.3782% on these sources. With exact probabilities and the finite encoder it was 0.3757%. At the primary allowance the paired median increase over the ideal was 0.2448 percentage point. Only 61 of 320 runs stayed within 0.1 point above their own ideal score. At sixteen times the allowance, 302 did.')
note('The old score is a demanding comparison','Even the ideal reader reached 0.382624% on only 11 of the 20 new sources. Neither 16,384 shots nor the primary allowance is a proved minimum. These numbers describe the fixed experiment and its sensitivity tests.')
end([('Shot sweep',file('sweep.csv')),('Per source',file('sources.csv')),('Paired scores',file('runs.csv')),('Predictions',file('predictions.npz')),('Calibration',file('experiment.py'))])


begin(7,'Precision   /   Follow-up analysis','Take the differences before rounding',
      'The same binary counts can succeed or fail depending on how the calculation preserves coherence between adjacent cuts.')
table([['Change at the primary count allowance','Median error','Worst','Below 5%'],
       ['Six fractional bits in source entries','3.899%','9.706%','222/320'],
       ['Eight fractional bits in source entries','1.313%','2.768%','320/320'],
       ['First moments rounded to 20 bits','11.500%','18.946%','0/320'],
       ['First moments rounded to 24 bits','1.127%','2.055%','320/320'],
       ['Independent signed steps of 2⁻²⁰ in moments','39.225%','68.442%','0/320'],
       ['Discard the imaginary quadrature','86.985%','152.315%','0/320']], [237,95,79,U-411],row=20)
p('Differentiation amplifies independent errors. For gaps Δ between successive cuts, unit errors in the entropy values can change the weighted absolute density by the following sharp amount. The triangle inequality gives the upper bound. Alternating signs attain it.')
equation(r'\sup_{\|\delta D\|_\infty\leq 1}\sum_i h_i\,|\delta\widehat{\cal E}_i|=\frac{1}{\pi}\sum_i\left(\frac{1}{\Delta_{i-1}}+\frac{1}{\Delta_i}\right)=149\,291.45\ \mathrm{(rounded)}.')
heading('A second calculation on the same counts')
p('This follow-up was designed after grading. Denote the entropy quadratic form by D(m) and its symmetric bilinear form by B. Before rounding, form three streams m, v and u with Fourier multipliers 1, i sin(kh)/h and −4 sin²(kh/2)/h². Round these separately. In exact arithmetic the neighboring moments are m ± hv + h²u/2.')
equation(r'E=h^2[B(m,u)+D(v)+h^2D(u)/4],\qquad O=2hB(m,v)+h^3B(v,u).',14)
equation(r'\widehat{\cal E}(a)=\frac{\cosh(h/2)\,E-\sinh(h/2)\,O}{2\pi a^2\sinh(h/2)\sinh h}.')
p('E is the even change of entropy and O its odd part. Expanding the two quadratic forms gives the original physical divided difference. With finite tables and no stream rounding the two calculations differed by at most 0.00000288 in absolute pointwise density.')
note('Exploratory result','With 20 fractional bits per stream the median error was 0.612% and all runs passed. Even 16 bits gave 0.693% and all passed. This uses three internal numbers per probe and cut, plus fine phase tables. No extra source shots are used. Fresh validation is still needed.')
end([('Locked tests',file('sweep.csv')),('Curvature implementation',file('stencil.py')),('Three-stream results',file('stencil.csv')),('Precision checks',file('stencil.txt'))])


begin(8,'Interpretation   /   Two obstructions','What the arithmetic structure leaves open',
      'Two arguments limit what we can infer from the successful experiment.')
heading('An allowed loss of phase within the tested family')
p('Pinch each accepted qubit in its modular basis. This height-zero projection on the grouped density matrix preserves the trace and unperturbed state. It commutes with the clock and respects independent repetition.')
equation(r'{\cal P}(A)=\frac{1}{2}(A+ZAZ),\qquad {\cal P}(Y)={\cal P}(-X)=0.')
p('Conditional on completion all counts are fair and no auxiliary flags are read. Take a pulse with amplitudes 1 and −0.75, widths 1.10 and 1.25, and centers −0.35 and 1.15. Shift both centers by 0.40 in log position for a second pulse.')
p('For their weighted energy vectors the absolute distance divided by the sum of their norms exceeds 34.6897%, certified by rational enclosures. Their 5% success sets are disjoint. Any reader of these counts succeeds with probability at most one half on at least one of the two inputs. Exhaustion only lowers success.')
heading('A limit even with a freely chosen receiver')
p('Now enlarge the class to smooth compactly supported pulses. For any fixed finite set of spectral samples, apply the product of the differential operators below to a narrow oscillatory bump in log position. Each required Fourier value vanishes.')
equation(r'\left[\prod_{k\in K}(\partial_t^2+k^2)\right][\chi(t)\sin(nt)].')
p('Normalize the derivative at the center. An offset copy between cuts adjusts the total energy. Translating to each of 399 nodes and scaling gives unit integrated energy and a different unit vector of sampled energy at each node. The data laws coincide. The worst success probability is at most 1/399 and worst expected relative error is at least 100%.')
p('For a fixed number of continuum coherent copies the same limits hold by letting n grow. These pulses approach vacuum in trace distance while keeping unit energy. This argument allows arbitrarily high frequency. It does not price preparation of those pulses within the primary allowance.')
note('Next discriminating test','Withhold the computed vacuum covariance. Estimate it from the same supply as the signal, then test on fresh sources to measure the cost of calibration.')
end([('Phase proof',file('PHASE.md')),('Rational certificate',file('phase_control.py')),('Uniform limits',file('OBSTRUCTION.md')),('Current representation',note_link('emergence',1))])
c.save()
with fitz.open(tmp/'body.pdf') as pdf:
    for pg,rect,data in formulas:
        with fitz.open(stream=data,filetype='pdf') as src:
            pdf[pg].show_pdf_page(rect,src,0)
    pdf.save('budget.pdf',garbage=4,deflate=True,use_objstms=1)
with fitz.open('budget.pdf') as pdf:
    for pg in pdf:
        assert len(pg.get_links())>=3 and '\ufffd' not in pg.get_text()
        assert all(ch[1] for span in pg.get_texttrace() for ch in span['chars']),pg.number+1
scratch.cleanup()
