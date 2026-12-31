"""Build the eight plates for Adaptive Mapper using the archived tables.

Pillow, ReportLab and pypdf are required. The published values and coordinates
are in plot_data.json. Only the geographic backdrops use raster exports.
"""
import math
import json
from itertools import combinations
from PIL import Image
from reportlab.lib.colors import HexColor
from pypdf import PdfWriter, PdfReader
from compose_figures import CITY_ORANGE, CITY_OUTLINE, MAP_PAD, map_region
from compose_figures import Plate, ROOT, WIDTH as W, TITLE, LETTER, TEXT, INK, WHITE, contrast_text

if not (ROOT / "plot_data.json").is_file():
    raise SystemExit("Run python figures/prepare_plot_data.py after preparing the paper results.")
FIGURE_DATA=json.loads((ROOT/'plot_data.json').read_text(encoding='utf-8'))
def load(rel):
    return FIGURE_DATA[rel]
info={int(r['node']):r for r in load("tables/nodes.csv")}
pos={int(r['node']):(float(r['x']),float(r['y'])) for r in load("tables/layout.csv")}
edges={(int(e['u']),int(e['v'])):int(e['shared']) for e in load("tables/edges.csv")}
cells=[t for t in load('tables/grids.csv') if t['run']=='frequency_local_5_20_42']
widthcells=[t for t in load('tables/grids.csv') if t['run']=='width_local_5_20_42']
cases=[56,59,62,64,68]
grey='#C3CDD3'; rail='#536876'; navy='#123D58'; teal='#096966'; gold='#AB492B'
blue='#1F5F90'; pale='#EFF5F6'
# Figs. 4–6 share a lightness contrast for local network roles. The map
# swatches and the continuous rank scales in Fig. 3 have separate meanings.
NODE_CONTEXT, NODE_FOCUS = '#A9C0D3', '#175861'
LINK, LINK_FOCUS = '#4B6072', '#2B5961'
FACE, OPEN_FACE = '#E9D9BD', WHITE
THREE_FACES = ('#E7D4B3', '#F5EBDC', '#CFAD83')
palette=['#183F79','#397BAB','#8DB8D4','#F0DFB9','#EAA563','#CD5337','#962338']
OCCUPANCY = ['#E4F4F2','#78C1B8','#1E7479','#123B59']
AGREEMENT = ['#F0F6F7','#C3E7DD','#70C0B2','#197979','#0C3754']
def tone(t,pal=palette):
    v=max(0,min(1,t))*(len(pal)-1)
    j=min(len(pal)-2,int(v))
    a,b=pal[j:j+2]
    return '#'+''.join(f'{round(int(a[k:k+2],16)*(1-v+j)+int(b[k:k+2],16)*(v-j)):02x}' for k in (1,3,5))
def color(i,key):
    return tone((69-int(info[i][key+'_rank']))/68)
def count(i):
    return int(info[i]['size'])
def radius(n):
    return 2.35+1.02*math.sqrt(n)

class Plot(Plate):
    def line(self,x,y,u,v,col=grey,w=.55,dash=()):
        p=self.pdf;p.saveState();p.setStrokeColor(HexColor(col));p.setLineWidth(w)
        if dash:p.setDash(*dash)
        p.line(x,self.height-y,u,self.height-v);p.restoreState()
    def box(self,x,y,w,h,fill=pale,edge=None,lw=.5):
        p=self.pdf
        if fill:p.setFillColor(HexColor(fill))
        if edge:p.setStrokeColor(HexColor(edge));p.setLineWidth(lw)
        p.rect(x,self.height-y-h,w,h,stroke=bool(edge),fill=bool(fill))
    def dot(self,x,y,r,col,stroke=None,lw=.5):
        p=self.pdf;p.setFillColor(HexColor(col))
        if stroke:p.setStrokeColor(HexColor(stroke));p.setLineWidth(lw)
        p.circle(x,self.height-y,r,stroke=bool(stroke),fill=1)
    def mid(self,x,y,s,size=8.5,font=TEXT,col=INK):
        self.label(x,y,str(s),size,font,col,'center')
    def edge(self,a,b,n=1,accent=False):
        self.line(*a,*b,rail if accent else '#98ADB8',.36+.19*math.sqrt(n))
    def keynode(self,x,y,i,sz=10,col=NODE_CONTEXT):
        self.dot(x,y,sz,col,INK,.65)
        self.mid(x,y+3,i,8.5,LETTER,contrast_text(col))
    def subgraph(self,x,y,w,h,coords,focal=()):
        xy={k:(x+w*u,y+h*v) for k,(u,v) in coords.items()}
        for i,j in combinations(sorted(xy),2):
            if (i,j) in edges:self.line(*xy[i],*xy[j],LINK,.8+.32*math.sqrt(edges[i,j]))
        for i,p in xy.items():
            self.keynode(*p,i,10,NODE_FOCUS if i in focal else NODE_CONTEXT)
    def network(self,x,y,key=None,factor=1,labels=True):
        if labels:
            # Fit the same component into each indicator panel. Preserve
            # circular symbols and use a separate strip for isolated nodes.
            isolates = sorted(set(pos) - {v for e in edges for v in e})
            xy = {i: (x+106+(u-106)*1.04, y+v*.91)
                  for i,(u,v) in pos.items() if i not in isolates}
            xy.update({i: (x+63+j*20.25, y+165) for j,i in enumerate(isolates)})
            assert all(math.dist(xy[i],xy[j]) >= radius(count(i))+radius(count(j))+.75
                       for i,j in combinations(xy,2))
        else:
            xy={i:(x+p[0]*factor,y+p[1]*factor) for i,p in pos.items()}
        for (i,j),n in edges.items():
            edge_color = '#94AABA' if n<5 else '#657F92'
            if factor < 1:
                edge_color = '#6D8390' if n<5 else '#475E6F'
            self.line(*xy[i],*xy[j],edge_color,max(.35,(.32+.20*math.sqrt(n))*factor))
        for i,(cx,cy) in xy.items():
            col=color(i,key) if key else teal
            self.dot(cx,cy,radius(count(i))*factor,col,INK,(.6 if i in cases+[10,13,63] else .35)*factor)
            if labels and i in cases+[10,13]:
                tc=contrast_text(col)
                self.mid(cx,cy+2.25*factor,i,6.65*factor,LETTER,tc)
        if labels:
            self.line(x+1,y+157,x+211,y+157)
            self.label(x+1,y+171,"Isolated nodes",7.35,TITLE)
            for i in isolates:
                cx,cy = xy[i]
                self.mid(cx,cy+11.6,i,7.05,TITLE)

def networks():
    second = 197
    f=Plot('fig03_networks','Node indicators on a common graph layout',second+192)
    for x,y,key,tag,title in [(1,0,'urban','a','Urbanization rate'),
                              (231,0,'tertiary','b','Tertiary share of GDP'),
                              (1,second,'gdp','c','GDP per capita')]:
        f.heading(x,y,tag,title)
        f.network(x,y+12,key)
    x,y=231,second
    f.heading(x,y,'d','Node means and ranks')
    f.label(x,y+29,'City count',8.4,TITLE)
    for u,n in [(73,1),(107,10),(146,25),(187,49)]:
        f.dot(x+u,y+26,radius(n),'#D3E9F7',INK,.5)
        f.mid(x+u,y+43,n,7.8,TITLE)
    f.label(x,y+53,'Rank by node mean',8.3,TITLE)
    for j in range(69):
        f.box(x+3*j,y+59,3.2,7,tone(j/68))
    f.frame(x,y+59,207.2,7)
    f.label(x,y+76,'69  Lowest',7.45,TEXT)
    f.label(x+207,y+76,'1  Highest',7.45,TEXT,INK,'right')
    top = y+83
    f.box(x,top,208,16,navy)
    for u,t in [(21,'Node'),(58,'Cities'),(103,'Urban'),(153,'Tertiary'),(192,'GDP')]:
        f.mid(x+u,top+11,t,7.8,TITLE,WHITE)
    for j,i in enumerate((56,59,62,63,64,68)):
        row=top+16+15*j
        if j%2==0:f.box(x,row,208,15,pale)
        for u,v in [(21,i),(58,count(i)),(103,info[i]['urban_rank']),(153,info[i]['tertiary_rank']),(192,info[i]['gdp_rank'])]:
            f.mid(x+u,row+10.3,v,8.1,TITLE if u==21 else TEXT)
    f.frame(x,top,208,106)
    f.save()

def path():
    from peer_figures import ningbo
    from transition_figures import transitions
    f=Plot('fig04_connections','Paths, triangles, peer comparisons and urban transitions',470)
    f.heading(0,0,'a','Shortest path')
    xs=[19+j*(W-38)/4 for j in range(5)]
    for j,(a,b) in enumerate(zip(cases,cases[1:])):
        p,q=xs[j:j+2]
        n=edges[min(a,b),max(a,b)]
        jac=n/(count(a)+count(b)-n)
        f.line(p,34,q,34,LINK,.67+.53*n)
        f.mid((p+q)/2,28,f'{n} ({jac:.1%})',8.7,TEXT)
    for x,i in zip(xs,cases):
        f.keynode(x,34,i,11.5,NODE_FOCUS if i==62 else NODE_CONTEXT)
    f.rule(0,54,W)
    # Use the actual intersections and the homology tests in the supplement.
    faces = {tuple(map(int,r['nodes'].split())): r['common_cities'].split(' | ')
             for r in load('tables/nerve.csv') if r['dimension']=='2'}
    states = {tuple(map(int,r['reference'].split())): r['reference_state']
              for r in load('tables/triangle_summary.csv')}
    triangles = {t for t in combinations(sorted(info),3)
                 if all(e in edges for e in combinations(t,2))}
    assert triangles - set(faces) == set(states)
    assert set(faces).issubset(triangles)
    assert states[16,21,39]=='nonzero' and states[35,37,51]=='boundary'
    assert all((*pair,62) in faces for pair in combinations((35,37,51),2))
    assert len(faces[10,13,26])==5
    nonzero = sum(v=='nonzero' for v in states.values())
    boundaries = sum(v=='boundary' for v in states.values())
    assert nonzero + boundaries == len(states)

    def shade(points,fill):
        shape=f.pdf.beginPath()
        for k,(px,py) in enumerate(points):
            (shape.lineTo if k else shape.moveTo)(px,f.height-py)
        shape.close()
        f.pdf.setFillColor(HexColor(fill))
        f.pdf.drawPath(shape,fill=1,stroke=0)

    # Compare the same three-edge outline with three different face structures.
    pitch=(W+9)/3
    examples=[('b','Filled triangle',(26,10,13)),
              ('c','Nonzero homology class',(16,21,39)),
              ('d','Boundary of three faces',(35,37,51))]
    for j,(tag,title,ids) in enumerate(examples):
        left=j*pitch
        u=left+(pitch-9)/2
        f.heading(left,60,tag,title)
        pts=[(u,91),(u-43,149),(u+43,149)]
        if tag=='b':
            shade(pts,FACE)
        if tag=='d':
            hub=(u,128)
            for (i,k),col in zip(combinations(range(3),2),THREE_FACES):
                shade([pts[i],pts[k],hub],col)
            for pt in pts:
                f.line(*pt,*hub,LINK_FOCUS,1.05)
            f.keynode(*hub,62,9.3,NODE_FOCUS)
        for i,k in combinations(range(3),2):
            f.line(*pts[i],*pts[k],LINK_FOCUS if tag=='b' else LINK,1.35)
        for p,node in zip(pts,ids):
            f.keynode(*p,node,10,NODE_FOCUS if tag=='b' else NODE_CONTEXT)

    # Each bar has its own denominator. The second partitions the unfilled set.
    f.heading(0,172,'e',f'All triangles ({len(triangles)})')
    def split_bar(x,w,n,m,col1,col2,a,b):
        y,h=189,9
        divider=w*n/(n+m)
        f.box(x,y,divider,h,col1)
        f.box(x+divider,y,w-divider,h,col2)
        f.line(x+divider,y,x+divider,y+h,INK,.5)
        f.frame(x,y,w,h)
        f.label(x,210,f'{n} {a}',8.35,TEXT)
        f.label(x+w,210,f'{m} {b}',8.35,TEXT,INK,'right')
    split_bar(14,194,len(faces),len(states),FACE,OPEN_FACE,'filled','unfilled')
    f.label(245,182.6,f'Unfilled triangles ({len(states)})',9.6,TITLE)
    split_bar(245,194,nonzero,boundaries,NODE_CONTEXT,NODE_FOCUS,'nonzero classes','boundaries')
    ningbo(f, load, top=219)
    transitions(f, load, top=280)
    f.save()

def workflow():
    from methods_overview import HEIGHT, WorkflowPanels

    class Schematic(WorkflowPanels, Plot):
        pass

    points = [(float(t['PC1']), float(t['PC2'])) for t in load('input/scores.csv')]
    bounds = []
    for scores in zip(*points):
        v = sorted(scores)
        bounds.append([v[0]] + [(v[j - 1] + v[j]) / 2 for j in (59, 117, 175, 233)] + [v[-1]])
    k = {(int(t['pc1']), int(t['pc2'])): int(t['k']) for t in cells}
    from statistics import mean
    sets = {int(t['node']): set(t['members'].split()) for t in load('input/reference.csv')}
    a,b = sets[56],sets[59]
    groups = a-b, a&b, b-a
    sizes = list(map(len,groups))
    assert sizes == [6,4,6] and sizes[1]==edges[56,59]
    gdp = {t['id']:float(t['gdp']) for t in load('input/profiles.csv')}
    means = [mean(gdp[i] for i in s) for s in groups]
    retained = len(load('input/indicators.csv'))
    assert len(points) == 291 and retained == 48
    assert len(k) == 25 and sum(k.values()) == 80
    assert len(info) == 69 and len(edges) == 192 and means[0]>means[1]>means[2]
    f = Schematic("fig01_workflow", "Urban profile transitions with adaptive Mapper", HEIGHT)
    f.preparation(len(points), retained)
    f.construction(points, bounds, k, len(info), len(edges))
    f.interpretation(sizes, means)
    f.save()

def cover():
    scatter_top, scatter_height = 20, 104
    lower_top = scatter_top + scatter_height + 19
    grid_top = lower_top + 30
    legend_top = grid_top + 119
    f=Plot('fig02_cover','Two covers of the same principal component scores',legend_top + 14)
    pts=[(float(t['PC1']),float(t['PC2'])) for t in load('input/scores.csv')]
    def scatter(x,y,mode):
        x0,y0=x+24,y
        w,h=184,scatter_height
        bounds=[]
        for values in zip(*pts):
            v=sorted(values)
            bounds.append([v[0]]+([(v[j-1]+v[j])/2 for j in (59,117,175,233)]
                            if mode=='frequency' else [v[0]+j*(v[-1]-v[0])/5 for j in range(1,5)])+[v[-1]])
        xx=lambda u:x0+(u+5)*w/23
        yy=lambda v:y0+h*(6-v)/15
        f.frame(x0,y0,w,h)
        for t in bounds[0]:f.line(xx(t),yy(bounds[1][0]),xx(t),yy(bounds[1][-1]),'#79919D',.62)
        for t in bounds[1]:f.line(xx(bounds[0][0]),yy(t),xx(bounds[0][-1]),yy(t),'#79919D',.62)
        # Outline the points on the equal-width grid to separate close cities.
        outline, pen = (INK,.32) if mode=='width' else (CITY_OUTLINE,.18)
        for p,q in pts:f.dot(xx(p),yy(q),1.22,CITY_ORANGE,outline,pen)
        for a in [-5,0,5,10,15]:
            f.mid(xx(a),y0+h+11,a,7.7,TEXT,INK)
        for b in [-8,-4,0,4]:
            f.label(x0-4,yy(b)+2.5,str(b),7.7,TEXT,INK,'right')
        f.label(x0-22,y0+2,'PC2',7.9,TITLE)
        f.label(x0+w,y0+h+11,'PC1',7.9,TITLE,INK,'right')
    for j,(mode,title,d) in enumerate([('width','Equal-width intervals',widthcells),('frequency','Equal-frequency intervals',cells)]):
        x=(W/2+7)*j
        f.heading(x,0,"ab"[j],title)
        scatter(x,scatter_top,mode)
        f.heading(x,lower_top,"cd"[j],['Equal width','Equal frequency'][j])
        f.label(x+210,lower_top+10.5,['9 empty cells','All 25 occupied'][j],8.3,TITLE,INK,'right')
        for q,col in enumerate(('base','extended')):
            a=x+7+q*108
            f.mid(a+47.5,grid_top-5,['Base grid','Extended grid'][q],8.4,TITLE)
            for cell in d:
                u,v,n=[int(cell[t]) for t in ('pc1','pc2',col)]
                x1=a+(u-1)*19;y1=grid_top+(5-v)*19
                p=tone(math.sqrt(n/146),OCCUPANCY) if n else '#FAF0DC'
                f.box(x1,y1,18.55,18.55,p)
                f.mid(x1+9.2,y1+12.3,n,8.35,LETTER if n>=10 else TITLE,contrast_text(p))
            f.frame(a,grid_top,94.55,94.55)
            f.mid(a+47.5,grid_top+106,'Total  '+str(sum(int(t[col]) for t in d)),8.25,TITLE,INK)
    f.line(0,legend_top-6,W,legend_top-6)
    f.label(1,legend_top+9,'Cities per cell',8.4,TITLE)
    for j,n in enumerate([0,5,10,20,40,80,146]):
        x=89+j*51
        f.box(x,legend_top,17,11,tone(math.sqrt(n/146),OCCUPANCY) if n else '#FAF0DC')
        f.frame(x,legend_top,17,11)
        f.label(x+21,legend_top+9,str(n),8.3,TITLE,INK)
    f.save()

def geography():
    # Two matched rows: national and regional maps, then the subgraph.
    gap, graph_w = 8.5, 99
    map_w = (W-graph_w-2*gap)/2
    detail_x, graph_x = map_w+gap, W-graph_w
    map_h = 2*MAP_PAD+(map_w-2*MAP_PAD)/1.304
    step = map_h+24
    from transition_figures import spatial
    f=Plot('fig05_geography','Regional and cross-regional memberships',2*step+66)
    for idx,(source,extent,detail,txt,sub) in enumerate([
        ('nodes_10_13_geography',(474,73,8109,5928),(3830,3890,6040,5580),'Nodes 10 and 13','Southern China'),
        ('node_62_geography',(616,129,8115,5880),(3490,2053,6954,4701),'Node 62','Central and eastern China')]):
        y=step*idx
        f.heading(0,y,"ad"[idx],txt)
        f.heading(graph_x,y,"be"[idx],"Selected overlaps")
        f.heading(detail_x,y,"cf"[idx],sub)
        with Image.open(ROOT/(source+'.png')) as im:
            for x,bounds in [(0,extent),(detail_x,detail)]:
                f.framed(map_region(im,bounds),x,y+15,map_w,map_h,700)
            if idx==0:
                samples=[(4430,2736,'10 (13 cities)'),(4711,2896,'13 (21 cities)')]
            else:
                samples=[(5404,2716,'49 cities in 14')]
            for j,(px,py,txt) in enumerate(samples):
                fill='#%02X%02X%02X' % im.getpixel((px,py))[:3]
                top=y+15+map_h-29+16*j
                f.box(graph_x+6,top,9,9,fill,INK,.45)
                f.label(graph_x+20,top+7.5,txt,8.25,TITLE)
                if idx:
                    f.label(graph_x+6,top+23.5,'provincial-level regions',8.15,TITLE)
        left_id,right_id,top_id,bottom_id = (10,13,26,28) if not idx else (51,62,60,65)
        coords={left_id:(.16,.5),right_id:(.84,.5),top_id:(.5,.18),bottom_id:(.5,.82)}
        graph_h = map_h-37
        f.frame(graph_x,y+15,graph_w,graph_h)
        f.subgraph(graph_x,y+15,graph_w,graph_h,coords,focal=(10,13,62))
    spatial(f, load, 2*step-5)
    f.save()

def coast():
    gap = 10
    with Image.open(ROOT/'node_68_geography_colored.png') as im:
        overview = map_region(im,(70,732,4160,5021))
        details = [
            ('Yangtze River Delta',(1930,762,4090,2150),'Wuxi, Suzhou and Ningbo'),
            ('Fujian coast',(1890,3505,2560,3921),'Xiamen'),
            ('Pearl River Delta',(540,4270,1510,4894),'Zhuhai and Shenzhen')]
        maps = [map_region(im,b) for _,b,_ in details]
        # Use a common height and let the visible coastline set each width.
        ratios = [m.width / m.height for m in maps]
        map_h = (W - 2*gap - 6*MAP_PAD) / sum(ratios)
        row_h = map_h + 2*MAP_PAD
        top_h = 163
        right_w = 2*MAP_PAD + (top_h-2*MAP_PAD) * overview.width / overview.height
        right = W - right_w
        left_w = right - gap
        row_y = 15 + top_h + 21
        f=Plot('fig06_coast','The six cities of node 68',row_y+row_h+14)
        f.heading(0,0,'a','Node 68 and its only neighbor')
        f.heading(right,0,'b','Eastern and southeastern China')
        f.frame(0,15,left_w,77)
        f.subgraph(0,15,left_w,77,{68:(.105,.5),64:(.46,.5),62:(.88,.21),69:(.88,.79)},focal=(68,))
        f.mid(.2825*left_w,46,'5 cities',8.2,TITLE,INK)
        f.label(1,105,"Cities in node 68",8.6,TITLE,INK)
        f.framed(overview,right,15,right_w,top_h,620)
        # Sample each original swatch, keeping labels scalable at print size.
        legend=[('Wuxi',2933),('Suzhou',2790),('Ningbo',2508),
                ('Xiamen',3074),('Shenzhen',2648),('Zhuhai',3216),
                ('Other research cities',3357),('Units not involved in Mapper',3499)]
        for j,(name,source_y) in enumerate(legend):
            x=(j%3)*left_w/3 if j<6 else (0 if j==6 else left_w*.46)
            row=j//3 if j<6 else 2
            top=110+row*20 + (5 if row==2 else 0)
            fill='#%02X%02X%02X' % im.getpixel((4355,source_y+40))[:3]
            f.box(x+2,top+2,11,11,fill,INK,.45)
            f.label(x+18,top+11,name,8.8,TEXT)
        f.rule(0,151,left_w)
        x = 0
        for j,((title,_,desc),region,ratio) in enumerate(zip(details,maps,ratios)):
            w = map_h * ratio + 2*MAP_PAD
            f.heading(x,row_y-15,"cde"[j],title)
            f.framed(region,x,row_y,w,row_h,620)
            f.mid(x+w/2,row_y+row_h+11.5,desc,8,TITLE,INK)
            x += w + gap
    f.save()

def sensitivity():
    """Compare co-membership and topology on the same nine adaptive covers."""
    from statistics import median

    def adaptive_rows(name):
        return [r for r in load("tables/"+name+".csv")
                if r['mode']=='frequency' and r['method']=='local']

    def setting(r):
        return int(r['r']), round(float(r['g'])*100)

    designs = {setting(row): row for row in adaptive_rows('designs')}
    runs = adaptive_rows('runs')
    sizes, extensions = (4,5,6), (15,20,25)
    assert set(designs)=={(r,g) for r in sizes for g in extensions}
    assert len(runs)==45
    for design, row in designs.items():
        seeds = [a for a in runs if setting(a)==design]
        assert sorted(int(a['seed']) for a in seeds)==list(range(42,47))
        for key in ('b0','b1','pair_jaccard'):
            values=[float(a[key]) for a in seeds]
            for suffix, fn in [('min',min),('median',median),('max',max)]:
                assert math.isclose(float(row[key+'_'+suffix]),fn(values))

    f=Plot('fig07_stability','Sensitivity of co-membership and nerve topology',254)
    # Align extension columns across the heatmaps and the two interval plots.
    for j,(key,title) in enumerate([("pair_jaccard_median","Agreement with reference"),
                                    ("across_seed_jaccard","Agreement across seeds")]):
        x=231*j
        f.heading(x,0,"ab"[j],title)
        for i,g in enumerate(extensions):
            f.mid(x+64+i*58,24,f'{g}%',8.4,TITLE)
        for i,r in enumerate(sizes):
            f.mid(x+15,40.5+i*19,f'{r} × {r}',8.45,TITLE)
            for q,g in enumerate(extensions):
                u,v=x+35+58*q,28+19*i
                a=float(designs[r,g][key])
                fill=tone(a,AGREEMENT)
                f.box(u,v,57.25,18.25,fill)
                f.mid(u+28.6,v+12.3,f'{a:.3f}',9.3,LETTER,contrast_text(fill))
        f.frame(x+35,28,173.25,56.25)
    f.label(35,98,'Median Jaccard similarity',8.6,TITLE)
    for i in range(110):
        f.box(158+2.25*i,91,2.4,7,tone(i/109,AGREEMENT))
    f.frame(158,91,247.65,7)
    for k in range(5):
        f.mid(158+k*61.875,107,f'{k*.25:g}',7.9,TITLE)
    f.line(0,112,W,112)

    # Shape as well as color encodes resolution. Offsetting the three
    # markers within an extension keeps coincident seed ranges visible.
    colors=('#1B659E','#078779','#D85818')
    def mark(x,y,series):
        col=colors[series]
        if series==0:
            f.dot(x,y,3.1,col,INK,.45)
        elif series==1:
            f.box(x-2.8,y-2.8,5.6,5.6,col,INK,.45)
        else:
            p=f.pdf.beginPath()
            p.moveTo(x,f.height-y+3.8)
            p.lineTo(x-3.5,f.height-y-2.6)
            p.lineTo(x+3.5,f.height-y-2.6)
            p.close()
            f.pdf.setFillColor(HexColor(col))
            f.pdf.setStrokeColor(HexColor(INK))
            f.pdf.setLineWidth(.45)
            f.pdf.drawPath(p,fill=1,stroke=1)

    def span(x,upper,lower,col):
        f.line(x,upper,x,lower,col,1.05)
        for y in (upper,lower):
            f.line(x-3.3,y,x+3.3,y,col,1.05)

    for j,(key,title,unit) in enumerate([('b0','Connected components',6),
                                         ('b1','Independent cycles in the nerve',3)]):
        x=231*j
        f.heading(x,116,'cd'[j],title)
        left,top,width,height=x+35,133,173.25,76
        def ordinate(n):
            return top+height*(1-float(n)/(5*unit))
        for tick in range(6):
            y=ordinate(tick*unit)
            f.label(left-5,y+2.7,str(tick*unit),7.8,TEXT,INK,'right')
            if 0<tick<5:
                f.line(left,y,left+width,y,'#C6D2DB',.5)
        f.frame(left,top,width,height)
        for q,g in enumerate(extensions):
            f.mid(left+29+58*q,219,f'{g}%',8.2,TITLE)
        f.mid(left+width/2,230,'Extension per side',8.2,TITLE)
        for series,r in enumerate(sizes):
            points=[]
            for q,g in enumerate(extensions):
                row=designs[r,g]
                u=left+29+58*q+(series-1)*8.5
                points.append((u,ordinate(row[key+'_median']),
                               ordinate(row[key+'_max']),ordinate(row[key+'_min'])))
            col=colors[series]
            for p1,p2 in zip(points,points[1:]):
                f.line(*p1[:2],*p2[:2],col,1.15)
            for u,v,hi,lo in points:
                span(u,hi,lo,col)
                mark(u,v,series)
    f.label(24,247,'Grid resolution',8.35,TITLE)
    for i,r in enumerate(sizes):
        u=105+i*62
        f.line(u-8,244,u+8,244,colors[i],1.15)
        mark(u,244,i)
        f.label(u+12,247,f'{r} × {r}',8.2,TITLE)
    span(300,238,250,rail)
    f.label(311,247,'Range across five seeds',8.35,TITLE)
    f.save()

def combine_plates(ids):
    merged = PdfWriter()
    for i in ids:
        fn, = ROOT.glob(f"fig{i:02d}_*.pdf")
        merged.append(PdfReader(fn))
    merged.add_metadata({"/Title": "Adaptive Mapper for cities | Figures",
                         "/Author": "Yiyang Hu, Yunan He, Jian Liu"})
    with (ROOT / "figures.pdf").open("wb") as out:
        merged.write(out)


if __name__ == "__main__":
    import argparse
    from peer_figures import reversals
    parser = argparse.ArgumentParser(description="Draw the six non-map figures by default.")
    parser.add_argument("--with-maps", action="store_true",
                        help="Also draw Figures 5 and 6 using local geographic backdrops.")
    args = parser.parse_args()
    jobs = {1: workflow, 2: cover, 3: networks, 4: path,
            7: sensitivity, 8: lambda: reversals(Plot, load)}
    if args.with_maps:
        names = ("nodes_10_13_geography.png", "node_62_geography.png",
                 "node_68_geography_colored.png")
        missing = [name for name in names if not (ROOT / name).is_file()]
        if missing:
            parser.error("Missing local map exports in figures/: " + ", ".join(missing))
        jobs.update({5: geography, 6: coast})
    for i in sorted(jobs):
        jobs[i]()
    combine_plates(sorted(jobs))
