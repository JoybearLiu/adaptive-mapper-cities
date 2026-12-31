"""Vector panels for the local peer graph and the two 45-fit analyses."""
from collections import Counter
from itertools import combinations
from math import floor, isclose
from statistics import median

from compose_figures import WIDTH as W, TITLE, LETTER, TEXT, INK, WHITE

REF = 'frequency_local_5_20_42'
DATA = 'sensitivity/tables/'
DESIGNS = ('original', 'refit')
TEAL, RUST = '#126D72', '#B44C2C'
GRID, DIV, PALE = '#D4DEE2', '#ADBDC6', '#EDF3F6'
SHADE = ('#BBDFDD', '#F4C9AD')
COLORS = (TEAL, RUST)


def number(x, digits=3):
    return f'{float(x):.{digits}f}'.replace('-', '−')


def ningbo(f, load, top):
    # The two edges of the entire local graph, not edges of the Mapper graph.
    rows = {int(r['expanded_node']): r for r in load('tables/peer_reversal_details.csv')
            if r['city'] == 'Ningbo'}
    assert sorted(rows) == [64, 68]
    a, b = rows[64], rows[68]
    assert a['shared_ids'] == b['shared_ids'] and len(a['shared_ids'].split()) == 5
    city = float(a['industrial_revenue'])
    means = [float(a['expanded_peer_mean']), float(a['shared_peer_mean']),
             float(b['expanded_peer_mean'])]
    signs = ['+' if city > m else '−' for m in means]
    assert signs == ['+', '+', '−']
    g, = (r for r in load(DATA+'cuts_by_city.csv') if r['run'] == REF
          and r['design'] == 'original' and r['city'] == 'Ningbo')
    assert [int(g[k]) for k in ['vertices','edges','flips','energy']] == [3, 2, 1, 4]
    f.rule(0,top,W)
    f.heading(0,top+7,'f','Ningbo')
    f.label(14,top+31,'Industrial revenue',8.55,TITLE)
    f.label(14,top+45,f'{city:,.0f} yuan per resident',8.4,TEXT)
    x = (163, 290, 417)
    y = top+30
    f.line(x[0],y,x[1],y,TEAL,1.65)
    f.line(x[1],y,x[2],y,RUST,1.8,(5,2.2))
    for u,txt,sgn,v in zip(x,('Node 64','Overlap','Node 68'),signs,means):
        f.dot(u,y,9.1,TEAL if sgn=='+' else RUST,INK,.55)
        f.mid(u,y+3.3,sgn,12,LETTER,WHITE)
        f.mid(u,top+14,txt,8.45,TITLE)
        f.mid(u,top+51,f'{v:,.0f}',8.55,TEXT)


def symbol(f, x, y, j, r=2.5, face=None):
    c=COLORS[j] if face is None else face
    if j==0:
        f.dot(x,y,r,c,INK,.42)
    else:
        d=.89*r
        f.box(x-d,y-d,d*2,d*2,c,INK,.42)


def refit_examples(f, load, top):
    """Construct the refitted examples from actual city sets and peer means."""
    groups = {int(r['node']):frozenset(map(int,r['members'].split()))
              for r in load(DATA+'refit_memberships.csv') if r['run']==REF}
    profiles = load('input/profiles.csv')
    y = {int(r['id']):float(r['industrial_revenue']) for r in profiles}
    audit = {r['city']:r for r in load(DATA+'cuts_by_city.csv')
             if r['design']=='refit' and r['run']==REF}

    def graph(city):
        row=audit[city]
        i=int(row['city_id'])
        parts={s for s in groups.values() if i in s and len(s)>=5}
        pairs=set()
        for a,b in combinations(parts,2):
            c=a & b
            if len(c)>=5:
                pairs.update((c,t) for t in (a,b) if t!=c)
        means={s:sum(y[j] for j in s if j!=i)/(len(s)-1)
               for s in parts | {c for c,t in pairs}}
        crossing={(c,t) for c,t in pairs if (means[c]-y[i])*(means[t]-y[i])<0}
        assert len(means)==int(row['vertices']) and len(pairs)==int(row['edges'])
        assert len(crossing)==int(row['flips'])
        return means,pairs,crossing,y[i]

    def signed(x, y, pos):
        f.dot(x, y, 6.4, TEAL if pos else RUST, INK, .5)
        f.mid(x, y+2.65, '+' if pos else '−', 9.6, LETTER, WHITE)

    # Node IDs label full groups. Counts on intersections include the focal city.
    f.heading(237, top, 'f', 'Rizhao')
    means, pairs, crossing, value = graph('Rizhao')
    assert len(crossing) == 8 and len(pairs) == 24 and round(value) == 149509
    f.mid(283, top+24, f'R = {len(crossing)}/{len(pairs)}', 8.5, TITLE)
    full = {41:(260,top+55), 50:(306,top+55), 51:(260,top+92), 43:(306,top+92)}
    xy = {groups[k]:point for k,point in full.items()}
    shared = {groups[41]&groups[50]:(283,top+37), groups[41]&groups[51]:(283,top+73.5),
              groups[43]&groups[51]:(283,top+110)}
    xy.update(shared)
    assert set(xy) == {s for c,t in crossing for s in (c,t)}
    for c,t in sorted(crossing, key=lambda e:(xy[e[0]],xy[e[1]])):
        f.line(*xy[c], *xy[t], RUST, 1.25, (3,1.5))
    for k,(x,y0) in full.items():
        signed(x, y0, value>means[groups[k]])
        f.mid(x+(-15 if x<283 else 15), y0+2.9, k, 8.45, TITLE)
    for c,(x,y0) in shared.items():
        signed(x, y0, value>means[c])
        f.label(x+10, y0+2.75, f'n = {len(c)}', 8.0, TEXT)

    f.heading(350, top, 'g', 'Ganzhou')
    means, pairs, crossing, value = graph('Ganzhou')
    assert pairs == {(groups[43],groups[69])} and not crossing and round(value) == 56225
    assert set(means) == {groups[k] for k in (27,43,69)}
    f.mid(396, top+24, f'R = {len(crossing)}/{len(pairs)}', 8.5, TITLE)
    f.mid(366, top+41, 'Node', 8.1, TITLE)
    f.label(441, top+41, 'Peer mean', 8.1, TITLE, INK, 'right')
    f.rule(353, top+45, 89)
    f.line(380, top+82, 380, top+108, TEAL, 1.45)
    for k,dy in [(27,57),(43,82),(69,108)]:
        mu = means[groups[k]]
        signed(380, top+dy, value>mu)
        f.mid(361, top+dy+2.8, k, 8.3, TITLE)
        f.label(441, top+dy+2.8, f'{mu:,.0f}', 8.3, TEXT, INK, 'right')


def reversals(Plot, load):
    """Two rows: reference edges and correlations, then tests and local graphs."""
    def table(name):
        return load(DATA+name+'.csv')
    fits = table('by_fit')
    stat = {(r['design'],r['metric']): r for r in table('associations')}
    dims = table('dimension_by_fit')
    edges = table('edges')
    perm = table('permutation_summary')
    raw = table('permutation_draws')
    assert len(fits)==len(dims)==90 and len(raw)==1999
    f = Plot('fig08_reversals', 'Node overlap and sensitivity to the choice of peers', 248)
    f.rule(0, 119, W)
    row = 126
    def vertical_title(x, y, text):
        f.pdf.saveState()
        f.pdf.translate(x, f.height-y)
        f.pdf.rotate(90)
        f.pdf.setFont(TITLE, 8.2)
        f.pdf.setFillColorRGB(0, 0, 0)
        f.pdf.drawCentredString(0, 0, text)
        f.pdf.restoreState()

    # A and B share axis titles. Their heading symbols also key C and D.
    for j,(design,title) in enumerate(zip(DESIGNS, ('Original','Refit'))):
        x = 110*j
        left,top,w,h = x+24,20,96,71
        f.label(x+9, 10.6, 'ab'[j], 13.1, LETTER)
        symbol(f, x+28, 7.2, j, 2.9)
        f.label(x+35, 10.6, title, 9.6, TITLE)
        data = [r for r in edges if r['run']==REF and r['design']==design]
        assert len(data)==(54,73)[j]
        xx = lambda t: left+w*(float(t)/.75)
        yy = lambda t: top+h*(.65-float(t))/.7
        for t in [0,.2,.4,.6]:
            u = yy(t)
            if not j:
                f.label(left-3, u+2.5, str(round(t*100)), 8.05, TEXT, INK, 'right')
            f.line(left, u, left+w, u, GRID, .4)
            f.mid(xx(t), top+h+10, f'{t:g}', 8.05, TEXT)
        f.frame(left, top, w, h)
        for a in data:
            symbol(f, xx(a['J']), yy(a['rate']), j, 1.85, SHADE[j])
        rho = stat[design,'edge_J_vs_rate']['reference']
        f.label(left+w-4, top+11.5, 'ρ = '+number(rho), 8.3, TITLE, INK, 'right')
    vertical_title(7, 55.5, 'Reversals (%)')
    f.mid(127, 112.5, 'Jaccard similarity', 8.25, TITLE)

    # Show estimates once, as dots and squares on their intervals.
    f.heading(244, 0, 'c', 'Spearman correlations')
    left,right = 292,443
    xx = lambda t: left+(float(t)+.65)*(right-left)/1.1
    for tick in [-.6,-.3,0,.3]:
        u = xx(tick)
        f.line(u, 20, u, 100, GRID if tick else '#4A5962',
               .45 if tick else .7, () if tick else (2.4,1.8))
        f.mid(u, 112.5, number(tick,1) if tick else '0', 8.05, TEXT)
    fields = [('Edge','edge_J_vs_rate'), ('Adjusted','edge_J_given_size'),
              ('City','city_mean_J_vs_rate'), ('Adjusted','mean_J_rate_given_T_sizes')]
    for i,(label,key) in enumerate(fields):
        y = 29+20.6*i
        f.label(245 if i%2==0 else 250, y+2.8, label, 8.2, LETTER if i%2==0 else TEXT)
        if i==2:
            f.line(244, y-10.3, right, y-10.3, GRID, .45)
        for j,design in enumerate(DESIGNS):
            vals = sorted(float(t[key]) for t in fits if t['design']==design)
            assert len(vals)==45
            v = [vals[k] for k in [0,11,22,33,44]]
            assert all(isclose(a,float(stat[design,key][k])) for a,k in
                       zip(v,('minimum','q25','median','q75','maximum')))
            lo,q1,md,q3,hi = map(xx,v)
            cy = y+(j-.5)*7.9
            f.line(lo, cy, hi, cy, COLORS[j], .85)
            for u in [lo,hi]:
                f.line(u, cy-1.8, u, cy+1.8, COLORS[j], .85)
            f.line(q1, cy, q3, cy, COLORS[j], 3.0)
            symbol(f, md, cy, j, 2.55)

    # Frequencies for the first dimension yielding benchmarks on both sides.
    f.heading(1, row, 'd', 'Pairwise overlaps')
    x0,top,w,h = 22,row+24,83,73
    vertical_title(6.6, top+h/2, 'Fits')
    step = w/17
    xx = lambda a: x0+(a+.5)*step
    yy = lambda a: top+h*(1-a/15)
    for k in [0,5,10,15]:
        f.label(x0-3, yy(k)+2.5, str(k), 8.05, TEXT, INK, 'right')
        if 0<k<15:
            f.line(x0, yy(k), x0+w, yy(k), GRID, .5)
    for j,design in enumerate(DESIGNS):
        series = [int(r['pair_first']) for r in dims if r['design']==design]
        assert len(series)==45 and median(series)==6 and min(series)>0 and max(series)<=16
        for k,n in Counter(series).items():
            f.box(xx(k)+(j-.5)*step*.43-step*.195, yy(n), step*.39, yy(0)-yy(n), COLORS[j])
    f.frame(x0, top, w, h)
    for k in range(0,17,4):
        f.mid(xx(k), row+107, k, 8.05, TEXT)
    f.mid(x0+w/2, row+118.5, 'Additional cities', 8.2, TITLE)

    # Median edge correlation across all 45 refits in each permutation.
    f.heading(119, row, 'e', 'Permutations')
    x0,w = 137,86
    xx = lambda z: x0+w*(float(z)+.5)/.60
    observed = float(stat['refit','edge_J_vs_rate']['median'])
    for j,(key,label) in enumerate([('shuffle','All cities'),('GDP5','GDP strata')]):
        rec, = (r for r in perm if r['variant']=='refit' and r['aggregation']=='median45'
                and r['statistic']=='edge_J' and r['shuffle']==key)
        data = [float(p['refit_edge_J_'+key]) for p in raw]
        assert isclose(median(data),float(rec['null_median']))
        bins = Counter(floor((v+.5)/.01) for v in data)
        assert 0<=min(bins) and max(bins)<60
        base = row+53+44*j
        f.label(119, base-29, label, 8.05, TITLE)
        f.label(x0+w, base-29, 'p = '+number(rec['p_two']), 8.05, TEXT, INK, 'right')
        assert max(bins.values())<=200
        f.label(x0-3, base-20.8, '200', 7.6, TEXT, INK, 'right')
        f.label(x0-3, base+1.5, '0', 7.6, TEXT, INK, 'right')
        f.line(x0, base-23, x0+w, base-23, GRID, .45)
        for k,n in bins.items():
            y = base-23*n/200
            f.box(xx(-.5+.01*k), y, w/60+.04, base-y, '#608BA2' if j==0 else '#405775')
        f.line(x0, base, x0+w, base, INK, .47)
        f.line(xx(observed), base-23, xx(observed), base+1, INK, .9, (2.8,1.8))
    for tick in [-.5,-.3,-.1,.1]:
        f.mid(xx(tick), row+107, number(tick,1), 8.05, TEXT)
    f.mid(x0+w/2, row+118.5, 'Median ρ', 8.25, TITLE)
    refit_examples(f, load, row)
    f.save()
