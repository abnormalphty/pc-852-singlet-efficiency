"""Build the Chinese reader's guide with ReportLab and macOS system fonts."""
from pathlib import Path
from fractions import Fraction as F
import math,re
from reportlab.pdfgen.canvas import Canvas
from reportlab.lib.pagesizes import A4
from reportlab.lib.colors import HexColor
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
import figures as fig
from figures import region
root=Path(__file__).resolve().parent
folder=Path('/System/Library/Fonts')
for alias,name,idx in [('CN','STHeiti Light.ttc',1),('Bold','STHeiti Medium.ttc',1),
    ('EN','Supplemental/Arial.ttf',0),('EB','Supplemental/Arial Bold.ttf',0),
    ('Mono','Supplemental/Courier New.ttf',0)]:
    pdfmetrics.registerFont(TTFont(alias,str(folder/name),subfontIndex=idx))
W,H=A4
L=46;R=W-L;M=R-L
ink='#122C3B';muted='#435E6B';teal='#006D67';red='#A83E23'
hair='#BBCFD1';pale='#E9F4F1';light='#F1F5F6'
c=Canvas(str(root.parent/'PC-852-zh.pdf'),pagesize=A4,invariant=True,lang='zh-CN')
c.setTitle('单态自旋的探测效率极限 | PC-852 中文导读')
c.setAuthor('Yi Tang')
c.setSubject('独立漏检、适用于所有方向的局域模型和贝尔不等式')
def tx(x,y,t,size=11.0,font='CN',color=ink,align='left'):
    t=str(t)
    bad=''.join(a for a in t if ord(a) not in pdfmetrics.getFont(font).face.charToGlyph)
    if bad:raise RuntimeError((font,bad,t))
    w=pdfmetrics.stringWidth(t,font,size)
    start=x-(w if align=='right' else w/2 if align=='center' else 0)
    if start<12 or start+w>W-10:raise ValueError((start,start+w,t))
    c.setFont(font,size);c.setFillColor(HexColor(color))
    c.drawString(start,y,t)
    return w
def line(x,y,u,v,color=hair,w=.55):
    fig.segment(c,(x,y),(u,v),color,w)
def rect(x,y,w,h,color):
    c.setFillColor(HexColor(color));c.rect(x,y,w,h,stroke=0,fill=1)
def para(y,text,x=L,w=M,size=11.1,lead=18.4,color=ink,font='CN'):
    tokens=re.findall(r'[a-zA-Z0-9.%+_/≠*×≤>=\-]+|.',text)
    s='';rows=[]
    for t in tokens:
        if s and pdfmetrics.stringWidth(s+t,font,size)>w:
            if t in '，。；、）！？”》…％' or s[-1] in '（“《':
                pre=s[:-1].rstrip()
                rows.append(pre);s=s[-1]+t
            else:rows.append(s.rstrip());s=t.lstrip()
        else:s+=t
    if s:rows.append(s.rstrip())
    for s in rows:
        tx(x,y,s,size,font,color);y-=lead
    return y
def top(j,tag,title,deck):
    c.bookmarkPage('page'+str(j))
    c.addOutlineEntry(title,'page'+str(j),0)
    tx(L,802,'PC-852',10,'EB',teal);line(L+49,800,L+49,810)
    tx(L+60,802,'量子信息   /   自旋单态',9,'Bold',muted)
    tx(R,802,tag,9,'CN',muted,'right')
    line(L,790,R,790)
    tx(L,744,title,24,'Bold')
    y=para(715,deck,size=11.5,lead=18.5,color=muted)
    if y<661:print('Check deck',j,y)
    line(L,48,R,48)
    tx(L,29,'Yi Tang   /   Beijing Normal University   /   2026 年 12 月 12 日',9,'CN',muted)
    tx(R,29,str(j).zfill(2)+'   /   08',9,'EB',muted,'right')
def sub(y,t):tx(L,y,t,15,'Bold',teal)
def foot(y,t):return para(y,t,size=9.6,lead=15,color=muted)
def pct(val):return '%.2f%%'%(float(val)*100)
def end():c.showPage()
def low(v):
    return '0.'+str(v*10**12//1).zfill(12)
ONE=1/region.C
EQ=F('0.76936257154942006193')
HX=F('0.624395630124')
HE=F('0.799219899955')
def p1():
    top(1,'主要结论','探测效率多高，才能排除局域模型？',
        '每次试验都发出一对处于自旋单态的粒子。两边各自任选方向测量，可能得到正、负或未点击。临界效率是局域模型还能完整解释所有观测数据的最高效率。')
    sub(658,'任意方向下，两个临界效率的范围')
    rect(L,532,M,107,pale)
    for y,name,a,b in [(607,'Bob 完美',ONE,HX),(565,'两侧效率相同',EQ,HE)]:
        tx(L+15,y,name,12,'Bold')
        tx(L+205,y,low(a),13.3,'EB',teal,'right')
        tx(L+252,y,'≤ 临界效率 <',12.0,'Bold',ink,'center')
        tx(L+304,y,low(b),13.3,'EB',red)
    line(L+15,589,R-15,589,'#BFD9D2')
    tx(L+15,541,'左端已有局域模型',9,'Bold',teal)
    tx(R-15,541,'右端及以上违反贝尔不等式',9,'Bold',red,'right')
    y=para(507,'下界向下取整，上界向上取整。与题面及社区提交的结果相比，单侧未决区间缩小了约 90%，等效率未决区间缩小了约 72%。两个精确值仍然未知。')
    sub(453,'当两侧效率不同时')
    fig.map_plot(c,L+56,206,M-82,214,'CN','Bold',True)
    y=foot(151,'实线左下方有局域模型，虚线右上方可排除局域模型。灰色区域是现有方法还无法判定的范围。曲线按网格绘制，临界点的判断以严格计算为准。')
    rect(L,66,M,46,light)
    tx(L+12,92,'为什么特别标出 80%？',11.3,'Bold')
    tx(L+12,76,'两侧效率恰好都是 80% 时，特定的 31 轴实验有局域模型。增加测量方向后，同样效率就能排除它。',9.9,'CN',ink)
    end()
def p2():
    top(2,'局域模型如何构造','把每一次漏检也算进去',
        '两侧效率都是 80% 时，做一万次试验，平均有 6400 次同时点击、两种单侧点击各 1600 次，以及 400 次同时漏检。分选出双击事件会丢掉判断局域性需要的信息。')
    sub(657,'同向测量时，一万次试验的期望次数')
    x=[L+66,L+196,L+315,L+443]
    rect(L,603,M,32,light)
    for u,s in zip(x,['Alice  /  Bob','正','负','未点击']):
        tx(u,614,s,10.8,'Bold',muted,'center')
    for j,(name,a,b,z) in enumerate([('正',0,3200,800),('负',3200,0,800),('未点击',800,800,400)]):
        y=582-j*27
        for i,(u,v) in enumerate(zip(x,[name,a,b,z])):
            tx(u,y,v,11.3,'Bold' if i==0 else 'EB',teal if i==0 or v==3200 else ink,'center')
        line(L,y-9,R,y-9)
    para(494,'同向测量时，两边只要都点击，自旋就一定相反。换一个夹角，四个双击格子的比例会变，但总双击率仍须等于两边效率的乘积。独立漏检要求的是最终统计表满足这个条件。')
    sub(436,'让两个探测器共用一套随机规则')
    para(411,'每次先抽取同一个随机旋转和正负号。两边只把各自的方向代入预先约定的函数，再分别掷随机硬币决定是否点击。Bob 的物理自旋取相反号。整个过程无需通信。')
    imgs=fig.wave_images()
    for j,(img,t) in enumerate(zip(imgs,['方向对应的符号','带点击概率的符号'])):
        x=L+j*(M/2+9);w=M/2-10
        c.drawImage(img,x,258,w,95)
        tx(x+w/2,366,t,10.6,'Bold',ink,'center')
    foot(238,'横向为一周的方位角，纵向为球面高度。青色与棕色区分正负。右图颜色越浅，在这个分支中点击的概率就越小。')
    sub(191,'先看一个只有两个分支的例子')
    para(166,'两组分支的权重分别为 753/1000 和 1047/1000。总权重为 9/5，归一化后单侧效率为 5/9。随机交换角色，再安排部分试验让两侧都不点击，就能让双方效率都达到 5/7。')
    foot(97,'英文证明第 5 至 8 页列出校正公式与全部系数。第 9 页给出三个分支的版本，只用 42 个整数系数就能使单侧效率达到 3/5。随机交换角色，再让 1/16 的试验同时静默，就能达到双侧 3/4。')
    end()


def p3():
    top(3,'贝尔不等式与精确解','有限组测量方向，能告诉我们什么？',
        '如果全方向的局域模型存在，把它限制到任何一组测量轴上，仍应得到局域模型。只要有一组轴违反了贝尔不等式，就足以排除全方向模型。')
    sub(655,'为什么两边都是 80% 时，方向选择如此重要')
    for i,t in enumerate(('15 条对边轴','6 条对顶点轴','10 条对面轴')):
        cx=L+(i+.5)*M/3
        fig.axes_draw(c,cx,578,54,i)
        tx(cx,506,t,10.4,'Bold',ink,'center')
    y=para(476,'让双方共用上图的 31 条轴。Bob 完美时，Alice 的临界效率是 63.159903…%。两侧效率相同时，临界值是 80.210165…%。分别混合 23 组和 35 组策略就能达到这两个值。')
    y=para(y-6,'Alice 仍用 31 条轴，Bob 再加 60 条。双方效率都是 80% 时，局域策略最高得 113968 分，单态能多得 25.06 分以上。增加更多方向后，排除阈值低于 79.9220%。')
    sub(352,'Alice 只用七条轴时，两个临界值都能精确求出')
    para(327,'Alice 的七条轴是三条坐标轴和四条立方体体对角线，Bob 可以选整个球面上的任意方向。单侧问题中，完美探测器在 Bob 一边。')
    line(L,293,R,293)
    for y,mode,value in [(272,'Bob 完美','6 / (6√2 + 4√3 − 6)   ≈   0.6373835250'),(242,'两侧效率相同','正根约为 0.8145295060，精确式见英文附录 A')]:
        tx(L+7,y,mode,11,'Bold',muted)
        tx(L+142,y,value,11,'Bold')
        line(L,y-10,R,y-10)
    fig.chamber_draw(c,L+6,102,147,102,True)
    tx(L+4,78,'双侧模型的多面体投影',9.4,'Bold',muted)
    tx(L+184,199,'为什么有限个顶点就能代表连续方向？',11.3,'Bold',teal)
    y=para(177,'把对称方向折叠到球面的一小块，再用多面体从外侧包住它。先固定 Alice 的隐藏变量分布，为每个顶点求出合法的 Bob 响应。',x=L+184,w=M-184,size=10.6,lead=16.8)
    para(y-5,'球面点可以表示成顶点的加权平均。所需的相关性随方向线性变化，所以 Bob 在本地按同样权重混合响应就能得到目标值。',x=L+184,w=M-184,size=10.6,lead=16.8)
    end()
def p4():
    top(4,'一个可以确定的结论','为什么交换两侧还不够？',
        '假设已经有最好的单侧模型。随机交换完美侧和漏检侧，再加入共同漏检，能得到最好的双侧模型吗？即使允许额外的本地处理，答案也是否定的。')
    rect(L,572,M,90,pale)
    tx(L+15,634,'从单侧模型转换，等效率上限低于',11.5,'Bold')
    tx(R-18,634,'76.8773%',14,'EB',red,'right')
    line(L+15,617,R-18,617,'#BFD9D2')
    tx(L+15,590,'直接构造双侧模型，可以达到',11.5,'Bold')
    tx(R-18,590,'76.93%',14,'EB',teal,'right')
    sub(538,'比较的范围')
    y=para(513,'每次试验只调用一次单侧模型。双方可以预先抽签决定哪一边完美，也可以在本地选择方向、改写自旋正负或删去点击。原本会漏检的一侧必须保留所有漏检。额外的随机数和装置内部的隐藏变量独立，双方都只能看到各自的输出。')
    sub(431,'用三个概率约束所有这类转换')
    y=para(406,'设单侧临界效率为 θ。固定测量方向和额外的随机选择。把处理后的两个点击率记为 u 和 v，其中 u 对应原来的漏检侧，用 w 表示处理后的双击率。')
    y=para(y-8,'要出现双击，原漏检侧必须先点击。这个事件的概率最多为 θ，而且它与原完美侧的整个输出独立，所以 w ≤ θv。同时双击必然包含第一侧的点击，故 w ≤ u。两式合起来得到')
    tx(L+M/2,286,'u + v  ≥  (1 + 1/θ) w',15,'Bold',teal,'center')
    y=para(256,'交换两侧不改变左边的和。把所有随机分支平均后，若两侧的效率都是 t，左边就是 2t，而独立漏检要求平均双击率为 t 的平方。于是')
    tx(L+M/2,191,'t  ≤  2θ / (1 + θ)  <  0.768772851324',14,'Bold',ink,'center')
    rect(L,80,M,80,light)
    para(137,'最后一步用了单侧贝尔上界。直接构造的双侧模型允许同一个分支中的两边都漏检，能达到 0.7693。这个差距很小，严格不等式已经足以把两类方法区分开。',x=L+12,w=M-24,size=10.7,lead=17.6)
    end()

def p5():
    top(5,'怎样从有限走向连续','方向越密，误差能有多大？',
        '给双方同一组测量轴，先求这个有限问题的临界效率。它一定是原题的上界。下面的估计说明，只要方向足够密，还能用同一个数给原题提供下界。')
    sub(656,'先规定每个方向到最近测量轴的距离')
    y=para(631,'每条轴在单位球面上标出两个相反的点。设最远处到最近标记的直线距离至多为 1/(1600×2ⁿ)。用 T 表示这组轴的临界效率，τ 表示原题的临界效率。')
    rect(L,490,M,89,pale)
    tx(L+M/2,547,'T / (1 + 202000 / Z)   ≤   τ   ≤   T',16,'Bold',teal,'center')
    tx(L+M/2,518,'Z 是等比数列 1，45001/45000，… 的前 n + 1 项之和。',10.7,'CN',ink,'center')
    sub(456,'为什么只做方向插值不够')
    y=para(431,'如果把双方的输入各自换成最接近的轴，即使他们原本选了同一方向，后续的平滑处理也可能让两人得到相同的自旋。单态要求这类双击的概率严格为零。')
    y=para(y-7,'构造先检查随机抽到的整套答案。如果某个 Alice 点击会与附近任一 Bob 答案冲突，就删去这个点击。删去的概率至多与网格间距的平方成正比。这一步不需要知道 Bob 实际选择的方向。')
    y=para(y-7,'再加入少量局域策略，分别修正双击率和自旋相关性。最后混合几种网格精度。较粗网格在小夹角上有一段保证不冲突的区域，恰好可以补偿细网格所需的修正，保持所有点击概率非负。')
    sub(217,'为什么还要单独寻找第 1 页的数值界')
    y=para(192,'这个公式能保证按任意指定误差逼近两个临界值，但收敛很慢。以绝对误差 0.001 为例，证明中的一组充分参数需要 n = 447999。这样的测量网格远远超出实际计算能力。')
    rect(L,71,M,57,light)
    tx(L+12,105,'python3 -I -B net_bound.py 0.001',11.3,'Mono',ink)
    tx(L+12,84,'只估算网格规模并核对常数。完整证明见英文附录 F 至 K。',10.3,'CN',muted)
    end()

def p6():
    top(6,'可手算的例子','两条轴就能把上下界对上',
        '把原题缩到每侧两个测量方向。Alice 选平面上的横轴和纵轴，Bob 选 (3, 4)/5 和 (3, −4)/5。这个例子的等效率临界值恰好是 5/6。')
    sub(656,'为什么超过 5/6 就不可能')
    y=para(631,'为便于计算，先把 Bob 的物理自旋反号。双方再把未点击记作 +1。任何局域模型都满足 CHSH 不等式，四组测量的乘积均值按前三项相加、最后一项相减，得分不超过 2。')
    y=para(y-6,'记两侧效率为 t。双击时四个相关值依次为 3/5、3/5、4/5、−4/5。只有一侧点击时均值为零，双方都未点击时乘积为 1。因此')
    rect(L,512,M,40,pale)
    tx(L+M/2,526,'(14/5) t² + 2 (1 − t)²  ≤  2，所以   t  ≤  5/6',14,'Bold',teal,'center')
    sub(479,'恰好 5/6 时，怎样用共享随机数复现')
    y=para(454,'从 72 张等可能的卡片中抽一张。下表给出五类卡片。Alice 的两列填好各自答案，0 代表未点击。Bob 的每列依次列出回答正、负、未点击的张数。')
    rect(L,378,M,28,light)
    for x,label in [(39,'张数'),(157,'Alice 两个答案'),(307,'Bob 方向一'),(435,'Bob 方向二')]:
        tx(L+x,388,label,10.6,'Bold',muted,'center')
    rows=[('25','+   +','25 / 0 / 0','5 / 10 / 10'),('25','+   −','5 / 10 / 10','25 / 0 / 0'),
          ('10','+   0','10 / 0 / 0','10 / 0 / 0'),('10','0   +','10 / 0 / 0','0 / 10 / 0'),
          ('1','0   0','0 / 0 / 1','0 / 0 / 1')]
    for j,row in enumerate(rows):
        y=358-25*j
        for x,t in zip((39,157,307,435),row):
            tx(L+x,y,t,11,'Bold' if x==157 else 'CN',ink,'center')
        line(L,y-8,R,y-8)
    y=para(225,'在同一类卡片内，Bob 每列按表中张数任意排好即可。双方只能读自己的所选列。另抛一枚共享的公平硬币，正面时所有非零答案同时变号。最后把 Bob 的自旋换回物理符号。')
    y=para(y-7,'每列都有 60 张点击，任取一对测量都有 50 张双击。以两个方向一为例，反号约定下乘积之和为 25 + (5 − 10) + 10 = 30，除以 50 正好是 3/5。共享硬币消除了正负偏差。')
    foot(93,'英文附录 L 给出更一般的公式。Alice 只有两个方向时，Bob 即使可以选择整个球面，也能用五类响应同时处理。不限制 Alice 的方向数时，本页的 5/6 不再是原题答案。')
    end()

def p7():
    top(7,'从理论到测量','方向略有偏差，结论还成立吗？',
        '把两边的探测效率都固定为 80%，只改变测量轴。下表给出两组足以排除局域模型的条件。角度一列假设单态理想，可见度一列假设方向准确。')
    sub(655,'两种测试的容许误差')
    rect(L,602,M,32,light)
    for x,label in [(69,'测试'),(239,'每条轴的方向误差'),(421,'可见度至少为')]:
        tx(L+x,613,label,10.8,'Bold',muted,'center')
    for j,row in enumerate([('较小的测试','不超过 0.37°','0.99992'),('较大的测试','不超过 1.41°','0.99878')]):
        y=580-32*j
        for x,t in zip((69,239,421),row):tx(L+x,y,t,11.4,'Bold' if x!=69 else 'CN',teal if x!=69 else ink,'center')
        line(L,y-10,R,y-10)
    y=para(515,'方向误差可以逐条不同。可见度指原本的自旋相关性按同一比例减弱，漏检概率不变。两种误差若同时存在，需使用英文附录 O 的联合公式。实际试验还有抽样波动，表中没有计入。')
    sub(432,'为什么不能只靠微调方向继续提高得分')
    y=para(406,'把贝尔不等式的系数固定后，各方向的自旋得分可以写成带权点积之和。我们为五个测试分别构造了一个矩阵，严格验证了任何方向组合都不能超过指定的得分。')
    y=para(y-6,'达到最高分时，所有方向之间的夹角都已确定，允许整体旋转或镜像。小幅偏离最优方向，损失至多与误差的平方成正比。若要再压低排除上界，可以改换贝尔不等式。')
    sub(288,'怎样复核 31 × 91 的测试')
    y=para(261,'压缩包中的 compact-91.json 给出每条轴的三个整数坐标。使用前把向量除以自身长度。Bob 的前 31 条轴与 Alice 相同，另 60 条轴增加了可以比较的测量组合。')
    y=para(y-6,'文件已把单态的负号吸收到得分系数里。直接把原始自旋记为 +1 或 −1，漏检记为 0。程序核对局域上限 113968 分，并用整数坐标重新算出单态得分超过 113993.0658 分。')
    rect(L,73,M,56,pale)
    tx(L+12,107,'python3 -I -B verify.py --part directions',11.3,'Mono')
    tx(L+12,88,'复核方向最优性和角度容差。局域上限的完整枚举另见 --part upper。',9.8,'CN',ink)
    end()

def p8():
    top(8,'证据与复核','怎样独立复核这些结果',
        '本稿使用 OpenAI Codex（GPT-6）进行推导、搜索、验证和写作。下面的程序可以复核证明中的计算。原题以专家评审为准，目前没有官方验证结论。')
    sub(656,'对照题面及社区提交的结果')
    rect(L,604,M,30,light)
    cx=[L+9,L+181,L+362]
    for x,u in zip(cx,['范围或来源','单侧临界效率','等效率临界效率']):
        tx(x,614,u,10.4,'Bold',muted)
    rows=[
        ('Pirinen 的构造','5000 / 9057','10000 / 14057'),
        ('较早的排除阈值','0.6350920780…','√(2/3)'),
        ('本稿下界',low(ONE),low(EQ)),
        ('本稿严格上界',low(HX),low(HE))]
    for j,r in enumerate(rows):
        y=584-27*j
        for i,(x,v) in enumerate(zip(cx,r)):tx(x,y,v,10.5,'Bold' if j>1 else 'CN',teal if j==2 else red if j==3 else ink)
        line(L,y-9,R,y-9)
    foot(475,'单侧上界的比较基准来自 Titov 的社区解答，双侧基准来自 Massar 等人的论文。')
    sub(421,'在解压后的 PC-852 目录中运行')
    cmds=[
        ('python3 -I -B verify.py --part example','复核两组简短构造，包括单侧 3/5 与双侧 3/4。无需编译器。'),
        ('python3 -I -B verify.py --part seven','复核七轴问题的两个精确解，包括所有顶点的概率。'),
        ('python3 -I -B -u verify.py','核对数值界与受限问题的证书，需 Python 3.10 或以上版本及 C++17 编译器。'),
        ('python3 -I -B simulate.py --model equal --angle 60','逐次模拟双侧探测，输出实测与理论的九格表。此演示另需 NumPy。')]
    for i,(cmd,note) in enumerate(cmds):
        y=392-i*48
        tx(L+2,y,cmd,11.2,'Mono',ink)
        tx(L+2,y-17,note,10,'CN',muted)
    sub(187,'原题、相关工作与复核记录')
    links=[('问题 #235','https://github.com/OpenRSI-Foundation/physics-commons/issues/235'),
        ('Pirinen 的预印本','https://github.com/eprnn/one-bit-qubit-simulation/tree/main/editions/singlet-detection-paper-v1'),
        ('Titov 的解答 #305','https://github.com/OpenRSI-Foundation/physics-commons/issues/305'),
        ('Massar 等人的论文','https://arxiv.org/abs/quant-ph/0205130')]
    for x,(t,u) in zip((L,L+100,L+230,L+364),links):
        w=tx(x,159,t,10.6,'Bold',teal)
        line(x,156,x+w,156,teal,.55)
        c.linkURL(u,(x,153,x+w,171),relative=0,thickness=0)
    para(125,'完整推导见英文证明。压缩包还包含有理数证书、检查程序、运行输出和工作日志。可选的数值积分程序独立复核了 257 个夹角下每一格的概率，严格结论由解析恒等式和区间计算给出。',size=10.7,lead=17.5)
    end()
if __name__=='__main__':
    p1()
    p2()
    p3()
    p4()
    p5()
    p6()
    p7()
    p8()
    c.save()

