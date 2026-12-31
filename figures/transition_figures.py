"""Cross-sectional transition and distance panels for Figs. 4 and 5."""
from statistics import mean
from compose_figures import WIDTH as W, TITLE, TEXT, INK, WHITE
from peer_figures import TEAL, RUST, DIV, GRID, DATA, symbol


def transitions(f, load, top):
    f.rule(0,top,W)
    f.line(192,top+8,192,top+104,DIV,.45)
    f.heading(0,top+6,'g','Cities shared by nodes 34 and 44')
    symbol(f,7,top+29,0,2.75)
    f.label(14,top+32,'No reversal',8.25,TEXT)
    symbol(f,94,top+29,1,2.75)
    f.label(101,top+32,'Reversal',8.25,TEXT)
    rows = load(DATA+'service_case.csv')
    flips = {r['city_id']:int(r['reversals']) for r in load(DATA+'transition_example.csv')}
    assert len(rows)==len(flips)==15 and sum(flips.values())==3
    a,m,b = [float(rows[0][k]) for k in ('left_mean','shared_mean','right_mean')]
    assert a<m<b and sum(int(r['between_exclusive']) for r in rows)==7
    xx = lambda t: 9 + 170*t/80000
    y = top+60
    f.box(xx(a),y-21,xx(b)-xx(a),42,'#E9DFC4')
    for v in (a,b):
        f.line(xx(v),y-21,xx(v),y+21,'#977840',.7)
    f.line(xx(m),y-21,xx(m),y+21,INK,.85,(2.5,1.5))
    f.line(xx(0),y+21,xx(80000),y+21,INK,.55)
    for k in range(0,81,20):
        x = xx(k*1000)
        f.line(x,y+21,x,y+24,INK,.6)
        f.mid(x,y+32,str(k),8,TEXT)
    f.mid(94,y+44,'Service revenue (1,000 yuan per resident)',8.1,TEXT)
    # Vertical displacement only prevents coincident city marks.
    placed = []
    for r in sorted(rows,key=lambda z:float(z['service_revenue'])):
        x=xx(float(r['service_revenue']))
        offset=next(h for h in (0,-7,7,-14,14,-21,21)
                    if all((x-u)**2+(h-v)**2>=44 for u,v in placed))
        placed.append((x,offset))
        symbol(f,x,y+offset,flips[r['city_id']],2.85)

    f.heading(200,top+6,'h','Intermediate edges')
    f.dot(207,top+29,2.7,TEAL,INK,.45)
    f.label(214,top+32,'Observed',8.25,TEXT)
    f.line(276,top+29,295,top+29,'#63859B',2.15)
    f.dot(285.5,top+29,2.35,WHITE,INK,.55)
    f.label(301,top+32,'Permuted',8.25,TEXT)
    rows = {r['metric']:r for r in load(DATA+'transition_null.csv')}
    xx = lambda x: 277+(float(x)-.2)*384
    for tick in [.2,.3,.4,.5,.6]:
        x=xx(tick)
        f.line(x,top+39,x,top+92,GRID,.5)
        f.mid(x,top+104,f'{100*tick:.0f}%',8,TEXT)
    for i,(k,label) in enumerate([('gdp','GDP per capita'),('service_revenue','Service revenue'),
                                 ('industrial_revenue','Industrial revenue'),('tertiary','Service share')]):
        r=rows[k]
        y0=top+44+i*14.5
        f.label(201,y0+2.8,label,8.15,TEXT)
        f.line(xx(r['q025']),y0+2.6,xx(r['q975']),y0+2.6,'#63859B',2.15)
        f.dot(xx(r['null_median']),y0+2.6,2.45,WHITE,INK,.5)
        f.dot(xx(r['median45']),y0-2.6,2.85,TEAL,INK,.45)

    top += 112
    f.rule(0,top,W)
    f.heading(0,top+5,'i','Service revenue reversals')
    for j,(x,title) in enumerate(((222,'Intermediate edges'),(349,'Other edges'))):
        symbol(f,x,top+12.7,j,2.75)
        f.label(x+7,top+15.6,title,8.25,TEXT)
    rows=load(DATA+'transition_peers.csv')
    xx=lambda v: 86+8.02*v
    for k in (0,10,20,30,40):
        x=xx(k)
        f.line(x,top+23,x,top+64,GRID,.5)
        f.mid(x,top+75,f'{k}%',8,TEXT)
    for i,(key,label) in enumerate((('any_pct','Sign change'),('margin5_pct','Both gaps > 5%'))):
        y=top+32+i*23
        f.label(3,y+2.8,label,8.25,TEXT)
        pairs=[{r['run']:float(r[key]) for r in rows if r['intermediate']==m} for m in ('1','0')]
        assert len(pairs[0])==45 and pairs[0].keys()==pairs[1].keys()
        assert all(v>pairs[1][k] for k,v in pairs[0].items())
        for j,values in enumerate(pairs):
            v=sorted(values.values())
            h=y+8.8*(j-.5)
            c=(TEAL,RUST)[j]
            f.line(xx(v[0]),h,xx(v[-1]),h,c,.75)
            f.line(xx(v[11]),h,xx(v[33]),h,c,3.1)
            symbol(f,xx(v[22]),h,j,2.9)


def spatial(f, load, top):
    gold = '#E6B66D'
    f.rule(0,top,W)
    f.heading(0,top+4,'g','Mean distance between cities in each group')
    f.dot(252,top+11.8,2.9,TEAL,INK,.45)
    f.label(258,top+14.5,'Adjusted p ≤ 0.05',7.8,TITLE)
    f.dot(340,top+11.8,2.9,gold,INK,.5)
    f.label(346,top+14.5,'Adjusted p > 0.05',7.8,TITLE)
    rows=load(DATA+'spatial_groups.csv')
    assert len(rows)==40
    x0,w = 9,W-20
    xx=lambda d:x0+w*d/1800
    for km in range(0,1801,300):
        u=xx(km)
        f.line(u,top+23,u,top+53,GRID,.45)
        f.mid(u,top+65,f'{km:,}',7.65,TEXT)
    f.label(0,top+29,'km',7.7,TITLE)
    slots=[]
    for r in sorted(rows,key=lambda r:float(r['distance_km'])):
        x=xx(float(r['distance_km']))
        for offset in [0,-6,6,-12,12,-18,18]:
            if all((x-a)**2+(offset-b)**2>31 for a,b in slots):
                break
        assert all((x-a)**2+(offset-b)**2>31 for a,b in slots) and x<W-4
        slots.append((x,offset))
        f.dot(x,top+41+offset,2.5,TEAL if float(r['p_holm'])<=.05 else gold,INK,.5)
    avg=mean(float(r['null_mean']) for r in rows)
    u=xx(avg)
    f.line(u,top+21,u,top+54,INK,.7,(2.2,1.5))
    f.label(u+5,top+28,'Permutation mean',7.6,TITLE)
