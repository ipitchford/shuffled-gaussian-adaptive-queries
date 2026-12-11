"""Render the one-page guide from the benchmark CSV. Needs ReportLab and DejaVu fonts.

Run from this directory: python3 make_brief.py. The DejaVu fonts are taken from
/usr/share/fonts/truetype/dejavu/ or, failing that, from an installed matplotlib.
"""
import csv, pathlib
from reportlab.pdfgen import canvas
from reportlab.lib.colors import HexColor
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.lib.pagesizes import A4
from reportlab.lib.utils import simpleSplit
def fontdir():
    system=pathlib.Path('/usr/share/fonts/truetype/dejavu')
    if (system/'DejaVuSans.ttf').exists():
        return system
    import matplotlib
    return pathlib.Path(matplotlib.get_data_path())/'fonts'/'ttf'
for k,name in [('s','Sans'),('b','Sans-Bold'),('r','Serif'),('h','Serif-Bold')]:
    pdfmetrics.registerFont(TTFont(k,str(fontdir()/('DejaVu'+name+'.ttf'))))
c=canvas.Canvas('privacy-decisions.pdf',pagesize=A4,initialFontName='s',invariant=1)
c.setTitle('What a privacy budget can guarantee after shuffling')
W,H=A4
ink='#1A3042';grey='#485A65';teal='#007160';coral='#B24932';muted='#A38FA8';white='#ffffff';rule='#D6DDDB'
def line(x,y,x2,y2,col=rule,w=0.7):
    c.setLineWidth(w);c.setStrokeColor(HexColor(col));c.line(x,H-y,x2,H-y2)
def t(x,y,s,size=10,font='s',color=ink,align='left'):
    c.setFont(font,size);c.setFillColor(HexColor(color))
    getattr(c,{'left':'drawString','right':'drawRightString','mid':'drawCentredString'}[align])(x,H-y,s)
def para(x,y,s,w=510,z=10.2,d=14.2,color=ink):
    for b in simpleSplit(s,'s',z,w):
        t(x,y,b,z,'s',color);y+=d
    return y
rows=list(csv.DictReader(open('benchmarks.csv')))
assert len(rows)==12 and rows[9]['combined_upper']=='0.690' and rows[11]['new_lower']=='0.6214'
assert rows[9]['poisson_upper']=='0.182' and rows[11]['poisson_upper']=='0.372'
t(40,36,'DIFFERENTIAL PRIVACY      /      DECISION GUIDE',9,'b',teal)
t(555,36,'11 DECEMBER 2026',8.5,'b',grey,'right')
line(40,49,555,49,teal,1.2)
t(40,84,'What shuffling can guarantee',24,'h')
para(40,109,'A training team wants a guarantee for every noisy batch sum it releases, taken together. The smaller the privacy budget ε, the stronger the promise. Which budgets can it defend?',515,10.5,15)
t(40,163,'Two decisions at noise multiplier 2',13.4,'b')
line(40,180,40,237,teal,3)
line(303,180,303,237,coral,3)
t(50,191,'5 passes     ε = 0.70 is valid',11,'b',teal)
para(50,209,'The exchange bound certifies 0.690. The published upper bound, 0.71, does not certify 0.70.',235,9.2,13)
t(313,191,'20 passes     ε = 0.60 fails',11,'b',coral)
para(313,209,'A new lower test on an allowed input pair shows that more than 0.6214 is needed. A final model could still reveal less.',240,9.2,13)
line(40,253,555,253)
t(40,281,'Where the minimum valid ε can lie',13.4,'b')
para(40,301,'1,000 equal batches per pass, freshly and secretly reshuffled. Zero-out. δ = 10⁻⁸. Each panel has its own scale.',518,9.05,13,grey)
line(40,323,60,323,muted,3)
t(65,326,'Mausberg (2026)',8.4,'s',grey)
line(169,323,189,323,teal,3.5)
t(194,326,'Combined interval',8.4,'s',grey)
t(555,326,'Open end excluded  /  Solid end sufficient',8.4,'s',grey,'right')
for j in (0,1):
    left=40+j*268
    spacing=2 if j==0 else .4
    low=4 if j==0 else 0
    high=12 if j==0 else 1.35
    def xp(v): return left+35+111*(float(v)-low)/(high-low)
    t(left,355,'Noise multiplier '+str(j+1),10.2,'b',ink)
    t(left,378,'Passes',7.3,'s',grey)
    t(left+246,378,'Bounds on ε',7.3,'s',grey,'right')
    for k in range(5 if j==0 else 4):
        v=low+k*spacing
        x=xp(v)
        line(x,387,x,538,rule,.5)
        t(x,378,f'{v:g}',7.2,'s',grey,'mid')
    for i,row in enumerate(rows[j*6:(j+1)*6]):
        y=398+i*26
        t(left+18,y+3,row['K'],9,'b',ink,'right')
        a,b,d,e=map(row.get,['reference_lower','reference_upper','new_lower','combined_upper'])
        line(xp(a),y-3,xp(b),y-3,muted,2.8)
        line(xp(d),y+3,xp(e),y+3,teal,3.3)
        c.setStrokeColor(HexColor(teal));c.setLineWidth(.9);c.setFillColor(HexColor(white))
        c.circle(xp(d),H-y-3,2.05,fill=1)
        c.setFillColor(HexColor(teal));c.circle(xp(e),H-y-3,2.05,fill=1)
        t(left+246,y+3,f'({d}, {e}]',8.8,'b' if j==1 and i in (3,5) else 's',ink,'right')
para(40,560,'At or below the open end, at least one allowed case fails; at or above the solid end, all pass; between them the guarantee is unresolved. A Poisson-sampling accountant at the same rate would give 0.182 and 0.372 for 5 and 20 passes at multiplier 2, but it is not valid for shuffled batches.',515,9.1,13,grey)
line(40,604,555,604)
t(40,630,'When these numbers apply',12.7,'b')
para(40,650,'One record keeps its place and contributes zero in the comparison data. Each response has Euclidean norm at most one. Add independent Gaussian noise to each sum, with standard deviation equal to the chosen multiplier in every coordinate. For a different clipping radius, multiply that deviation by the radius.',515,9.45,13.3)
para(40,715,'Queries can use earlier noisy answers. The guarantee assumes the analyst cannot see the hidden order or other private state. Reusing the same permutation requires a different calculation.',515,9.45,13.3)
line(40,754,555,754,teal,.9)
para(40,774,'Source  •  Asymptotic worst cases and finite certificates for shuffled Gaussian mechanisms with adaptive queries, §9, Table 5. The exchange bound supplies seven upper endpoints: verified arithmetic for inequalities proved by hand, not machine-checked. S. Mausberg (2026), Table I, supplies the other five and the earlier intervals, transcribed and not rerun. Mathematical bounds for the stated model; no implementation has been audited.',515,8.25,11.7,grey)
t(40,822,'https://doi.org/10.5281/zenodo.23244258',8.3,'b',teal)
c.linkURL('https://doi.org/10.5281/zenodo.23244258',(40,14,275,32))
c.save()
