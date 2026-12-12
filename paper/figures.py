"""Generate the research note's vector figure and seven-axis coefficient table."""
from pathlib import Path
from fractions import Fraction as F
from math import sqrt
from reportlab.pdfgen import canvas
from reportlab.lib.colors import HexColor
import json
ROOT=Path(__file__).resolve().parent
def cert(name):
    return json.loads((ROOT.parent/'certificates'/f'{name}.json').read_text())
def seeds():
    w=[6232,2520,2392,2028,2236,1169,936,1428,2204,1412,372,632]
    rows=[]
    for i,(a,v) in enumerate(zip(cert('seven')['seeds'],w),1):
        def col(L):
            return r'$\big(' + r'\,'.join(r'\makebox[1.5em][r]{$'+str(x)+'$}' for x in L)+r'\big)$'
        rows.append(r'%d & %s & %s & $%d$ & $%d$\\'%(i,col(a[:7]),col(a[7:14]),a[-1],v))
    (ROOT/'seeds.tex').write_text('\n'.join(rows)+'\n')
def intervals():
    d=cert('lower')
    C=sum([F(d['zonal_cap'])]+[F(b['cap']) for b in d['branches']])
    lowone=float(1/C)
    equal=float(F('0.76936257154942006193'))
    navy='#122c3b'
    muted='#4b6371'
    teal='#006d67'
    orange='#a83e23'
    ref='#98aeb8'
    c=canvas.Canvas(str(ROOT/'intervals.pdf'),pagesize=(468,134),invariant=True)
    c.setTitle('Bounds for one perfect detector and equal detectors')
    def label(x,y,t,font='Helvetica',size=9,color=muted,align='left'):
        c.setFillColor(HexColor(color));c.setFont(font,size)
        {'left':c.drawString,'right':c.drawRightString,'center':c.drawCentredString}[align](x,y,t)
    def X(u):return 110+(u-.54)*344/.29
    def line(x,y,u,v,color,width):
        c.setStrokeColor(HexColor(color));c.setLineWidth(width);c.line(x,y,u,v)
    c.setLineCap(0)
    for i in range(55,81,5):
        x=X(i/100)
        line(x,19,x,122,'#d5e3e5',.6)
        label(x,6,'%d%%'%i,size=8.2,align='center')
    line(0,74,468,74,'#d5e3e5',.55)
    for y,title,lo,hi,a,b in [(88,'One perfect',5000/9057,.63509207805479045,lowone,.6243956301239331),
                               (32,'Both equal',10000/14057,sqrt(2/3),equal,.7992198999548647)]:
        label(0,y+30,title,'Helvetica-Bold',10,navy)
        label(0,y+14,'Reference bounds',size=8.7)
        label(0,y-2,'This work','Helvetica-Bold',8.7,navy)
        line(X(lo),y+17,X(hi),y+17,ref,3)
        line(X(a),y+1,X(b),y+1,navy,4)
        for x in (X(lo),X(hi)):line(x,y+13,x,y+21,muted,.8)
        for x,color in [(X(a),teal),(X(b),orange)]:
            c.setFillColor(HexColor(color));c.circle(x,y+1,3,stroke=0,fill=1)
        for s,x in [(lo,X(lo)),(hi,X(hi))]:
            label(x,y+23,'%.2f%%'%(100*s),size=8.5,align='center')
        label(X(a)-6,y-2,'%.2f%%'%(100*a),'Helvetica-Bold',9,teal,'right')
        label(X(b)+6,y-2,'%.2f%%'%(100*b),'Helvetica-Bold',9,orange,'left')
    c.showPage()
    c.save()
if __name__=='__main__':
    seeds()
    intervals()


# Other illustrations are drawn from the same geometric and polynomial data.
import math, itertools, sys
sys.path.insert(0,str(ROOT.parent))
import geometry, seven, region
from reportlab.lib.utils import ImageReader
from PIL import Image
from math import pi,cos,sin
ink='#122c3b'
muted='#455f70'
teal='#006d67'
orange='#a83e23'
edge='#9eb8c1'
paper='#ffffff'
def lab(c,x,y,s,size=9,bold=False,color=ink):
    c.setFont('Helvetica-Bold' if bold else 'Helvetica',size)
    c.setFillColor(HexColor(color))
    c.drawCentredString(x,y,s)
def segment(c,a,b,color=edge,size=.55):
    c.setStrokeColor(HexColor(color))
    c.setLineWidth(size)
    c.line(*a,*b)
def disk(c,x,y,r,color):
    c.setFillColor(HexColor(color))
    c.circle(x,y,r,stroke=0,fill=1)
def makefig(fn,w,h):
    c=canvas.Canvas(str(ROOT/(fn+'.pdf')),pagesize=(w,h),invariant=True)
    c.setTitle(fn.capitalize())
    return c
def finish(c):
    c.showPage()
    c.save()
def axes_draw(c,cx,cy,R,idx):
    phi=(1+sqrt(5))/2
    vec=[[float(a)+float(b)*phi for a,b in v] for v in geometry.VEC]
    def dot(x,y):return sum(a*b for a,b in zip(x,y))
    def unit(v):
        z=sqrt(dot(v,v))
        return [x/z for x in v]
    def cross(a,b):
        return [a[(i+1)%3]*b[(i+2)%3]-a[(i+2)%3]*b[(i+1)%3] for i in range(3)]
    V=[unit(x) for x in vec]
    ic=[tuple(t*z for z in V[i]) for i in geometry.BLOCKS[1] for t in (1,-1)]
    n=unit([.375,.36,1.])
    U=unit(cross([0,1,0],n))
    W=unit(cross(n,U))
    def proj(x):return cx+R*dot(x,U),cy+R*dot(x,W)
    def mean(points):return [sum(z)/len(points) for z in zip(*points)]
    edges=[(x,y) for x,y in itertools.combinations(ic,2) if dot(x,y)>.44]
    faces=[(x,y,z) for x,y,z in itertools.combinations(ic,3) if min(dot(x,y),dot(y,z),dot(x,z))>.44]
    bodies=[list(map(mean,edges)),ic,list(map(mean,faces))]
    assert list(map(len,bodies))==[30,12,20]
    for p in bodies[idx]:
        assert max(abs(dot(unit(p),V[i])) for i in geometry.BLOCKS[idx])>1-1e-9
    for x,y in edges:segment(c,proj(x),proj(y),'#c7d5d9',.48)
    for f in sorted(faces,key=lambda f:dot(mean(f),n)):
        z=dot(unit(mean(f)),n)
        if z<0:continue
        v=c.beginPath()
        v.moveTo(*proj(f[0]))
        v.lineTo(*proj(f[1]));v.lineTo(*proj(f[2]));v.close()
        c.setStrokeColor(HexColor('#90a9b3'))
        c.setFillColorRGB(.84+.13*z,.9+.09*z,.92+.08*z)
        c.setLineWidth(.55)
        c.drawPath(v,stroke=1,fill=1)
    def near(p):
        return any(dot(unit(mean(f)),n)>0 and all(q in f for q in p) for f in faces)
    for v in [edges,[(x,) for x in ic],faces][idx]:
        if not near(v):continue
        px,py=proj(mean(v))
        disk(c,px,py,2.55,paper)
        disk(c,px,py,1.88,[teal,orange,'#305983'][idx])
def axes():
    c=makefig('axes',468,108)
    for i,lab1 in enumerate(['15 edge axes','6 vertex axes','10 face axes']):
        axes_draw(c,78+i*156,62,45,i)
        lab(c,78+i*156,4,lab1,9,True)
    finish(c)

def wave_images():
    W,H=840,328
    bg=(248,250,250)
    pos=(0,109,103)
    neg=(171,65,36)
    lam=204020/970299
    u=[cos(6*pi*(i+.5)/W) for i in range(W)]
    maps=[bytearray(),bytearray()]
    for i in range(H):
        t=1-(i+.5)*(2/H)
        w=(1-t*t)**1.5
        for z in u:
            s=(8+24*t*t-19*t**4+2*t**6+57*t*(1-t*t)*w*z+6*w*w*(2*z*z-1))/20
            f=t-lam*w*z
            val=s*f/.753
            assert s>=0 and abs(val)<=1
            col=pos if f>0 else neg
            for buf,q in zip(maps,(.9,abs(val))):
                buf.extend(round(a+(b-a)*q) for a,b in zip(bg,col))
    return [ImageReader(Image.frombytes('RGB',(W,H),bytes(u))) for u in maps]
def waves():
    c=makefig('wave',468,122)
    for i,(title,img) in enumerate(zip(['Shared sign rule g','Signed click response h / c'],wave_images())):
        x=21+i*236
        c.drawImage(img,x,19,207,81)
        lab(c,x+103.5,108,title,9.5,True)
        for j,v in enumerate(['0°','180°','360°']):lab(c,x+j*103.5,6,v,8,False,muted)
        for j,v in enumerate(['-1','0','1']):lab(c,x-10,17+j*40,v,8,False,muted)
    finish(c)

def chamber_data(equal):
    K=seven.K
    from contextlib import redirect_stdout
    import io
    d=cert('seven' if equal else 'seven_one')
    if equal:
        with redirect_stdout(io.StringIO()):
            M,nf,*_=seven.certify_bell(d)
        norms=[seven.dot(v,v).approx().sqrt() for v in M]
    else:
        M=[[K(1),K(0),K(0)],[K(1),K(1),K(0)]]
        norms=[geometry.I(2).sqrt()]
        nf=[{2:K(1)},{3:K(1)}]
    C=seven.chamber_planes(M,nf,d['normals'])
    vertices=[]
    contacts=[]
    sides={}
    for t,(f,_,_) in enumerate(d['vertices']):
        pos=[float(seven.value(z,[geometry.I(1)]*3+norms).lo) for z in seven.intersection(C,f)]
        vertices.append((pos[1]/pos[0],pos[2]/pos[0]))
        for e in itertools.combinations(f,2):sides.setdefault(e,[]).append(t)
    for v in M+[[K(1)]*3]:
        t=[float(a.approx().lo) for a in v]
        contacts.append((t[1]/t[0],t[2]/t[0]))
    return vertices,sides,contacts
def chamber_draw(c,x,y,w,h,equal):
    v,edges,ct=chamber_data(equal)
    pos=[(x+a*w,y+b*h) for a,b in v]
    for face,L in edges.items():
        if len(L)!=2:continue
        u,t=(pos[i] for i in L)
        segment(c,u,t,teal if min(face)<3 else '#72969f',.95 if min(face)<3 else .49)
    for u,t in pos:disk(c,u,t,.74 if equal else .94,teal)
    for a,b in ct:
        disk(c,x+a*w,y+b*h,2.6,paper)
        disk(c,x+a*w,y+b*h,1.85,orange)
def chambers():
    c=makefig('chambers',468,122)
    for i,t in enumerate(['Perfect Bob','Equal efficiencies']):
        x=13+i*236
        chamber_draw(c,x,8,192,103,bool(i))
        lab(c,x+47,95,t,9.5,True)
        lab(c,x+47,81,['70 vertices','336 vertices'][i],9,False,muted)
    finish(c)
if __name__=='__main__':
    axes()
    waves()
    chambers()


if __name__=='__main__':
    rows=[]
    for a in (100,95,90,85,80,75,70,65):
        lo,hi=region.transition(F(a,100))
        rows.append('%.2f & %.6f & %.6f'%(a/100,float(lo),float(hi)) + chr(92)*2)
    (ROOT/'slices.tex').write_text(chr(10).join(rows)+chr(10))

def map_plot(c,x,y,w,h,label_font='Helvetica',bold_font='Helvetica-Bold',cn=False):
    X=lambda a:x+(a-.6)*w/.4
    Y=lambda b:y+(b-.6)*h/.4
    def annotate(x,y,t,size=9,bold=False,col=ink,rotate=0):
        c.saveState()
        c.translate(x,y);c.rotate(rotate)
        c.setFont(bold_font if bold else label_font,size)
        c.setFillColor(HexColor(col))
        c.drawCentredString(0,0,t)
        c.restoreState()
    lo=[];hi=[]
    for i in range(600,1001):
        a=i/1000
        p,q=region.transition(F(i,1000),6)
        lo.append((X(a),Y(float(p))))
        hi.append((X(a),Y(min(1,float(q)))))
    def path(pts,col,thick=0,dash=None):
        g=c.beginPath();g.moveTo(*pts[0])
        for t in pts[1:]:g.lineTo(*t)
        if not thick:g.close()
        c.saveState()
        if dash:c.setDash(dash)
        c.setStrokeColor(HexColor(col));c.setFillColor(HexColor(col))
        c.setLineWidth(thick);c.drawPath(g,stroke=int(thick>0),fill=int(thick==0))
        c.restoreState()
    path(lo+[(x+w,y),(x,y)],'#e1f1ed')
    path(hi+list(reversed(lo)),'#e9edf1')
    path(hi+[(x+w,y+h)],'#f8e7df')
    for t in range(60,101,5):
        a=t/100
        segment(c,(X(a),y),(X(a),y+h),'#c7d6db',.4)
        segment(c,(x,Y(a)),(x+w,Y(a)),'#c7d6db',.4)
        annotate(X(a),y-13,str(t)+'%',8.5,False,muted)
        annotate(x-16,Y(a)-3,str(t)+'%',8.5,False,muted)
    segment(c,(x,y),(x+w,y),muted,.65)
    segment(c,(x,y),(x,y+h),muted,.65)
    path(lo[16:],teal,1.65)
    path(hi[24:],orange,1.65,[4,2])
    annotate(X(.699),Y(.713),'有局域模型' if cn else 'Local construction',11,True,teal)
    annotate(X(.916),Y(.916),'违反贝尔不等式' if cn else 'Bell violation',11,True,orange)
    annotate(X(.867),Y(.616),'未判定' if cn else 'Undetermined',10,True)
    yl=Y(.637)
    segment(c,(X(.867),yl),(X(.902),Y(.687)),ink,.8)
    disk(c,X(.902),Y(.687),1.6,ink)
    segment(c,(X(.80),Y(.80)),(X(.83),Y(.835)),ink,.85)
    disk(c,X(.8),Y(.8),4,paper)
    disk(c,X(.8),Y(.8),2.6,ink)
    annotate(X(.856),Y(.844),'两侧 80%' if cn else '80% each',9,True)
    annotate(X(.8),y-29,'Alice 探测效率' if cn else 'Alice efficiency',10,True)
    annotate(x-39,Y(.80),'Bob 探测效率' if cn else 'Bob efficiency',10,True,rotate=90)
def region_map():
    rows=[]
    for i in range(100,64,-5):
        a=F(i,100)
        b,d=region.transition(a,6)
        rows.append(r'%.2f & %.6f & %.6f\\'%(float(a),float(b),float(d)))
    (ROOT/'slices.tex').write_text('\n'.join(rows)+'\n')
    c=makefig('region',468,270)
    map_plot(c,55,34,390,222)
    finish(c)
if __name__=='__main__':
    region_map()

