"""Vector panels for Figure 1. The data preparation drawings are schematic.

The PCA scores, local k values, network layout, membership counts and node
means are read by adaptive_figures.workflow.
"""
from reportlab.lib.colors import HexColor
from reportlab.pdfbase import pdfmetrics
from compose_figures import CITY_ORANGE, CITY_OUTLINE, WIDTH, INK, WHITE, LETTER, TITLE, TEXT, contrast_text

GAP = 14
TOP = 17
TOP_END = 131
LOWER = 159
HEIGHT = 258


def layout(*widths):
    """Allocate the remaining line width to the final panel."""
    left = 0
    panels = []
    for width in widths:
        panels.append((left, width))
        left += width + GAP
    panels.append((left, WIDTH - left))
    return panels


DATA, COVER, COUNTS, GRAPH = layout(104, 100, 95)
PAIR, SHARED, PROFILE = layout(113, 131)
NAVY = "#193F5A"
BLUE = "#2E6791"
TEAL = "#0B6969"
LIGHT = "#9EAAB6"
GOLD = "#E6A246"
GREEN, ORANGE = "#258484", "#D58142"
MINT = "#A8DFDA"
# Use one part of the lightest cell color to three parts white.
PALE_MINT = "#" + "".join(f"{(int(MINT[j:j+2], 16) + 3*255 + 2) // 4:02X}" for j in (1,3,5))
# Fill, keyline, and arrow colors for each stage.
STAGES = (
    ("#FFF6E3", "#9E9076", "#295F84"),
    ("#FDEFEF", "#AC868A", "#106A68"),
    (PALE_MINT, "#589C96", "#8C592A"),
)


class WorkflowPanels:
    """Uses the same graphics primitives and typography as Figures 2–7."""

    def poly(self, points, fill, stroke=None, pen=.6):
        p = self.pdf.beginPath()
        for i, (x, y) in enumerate(points):
            (p.moveTo if i == 0 else p.lineTo)(x, self.height - y)
        p.close()
        self.pdf.setFillColor(HexColor(fill))
        if stroke:
            self.pdf.setStrokeColor(HexColor(stroke))
            self.pdf.setLineWidth(pen)
        self.pdf.drawPath(p, fill=1, stroke=bool(stroke))

    def arrow(self, x1, x2, y, col, scale=1):
        self.line(x1, y, x2 - 3 * scale, y, col, 1.15 * scale)
        self.poly([(x2, y), (x2 - 4.4 * scale, y - 2.6 * scale),
                   (x2 - 4.4 * scale, y + 2.6 * scale)], col)

    def stage(self, i, title, panels, top, bottom):
        fill, rule, accent = STAGES[i]
        left = panels[0][0]
        right = sum(panels[-1])
        self.heading(left, top - 17, "abc"[i], title)
        start = left + 21 + pdfmetrics.stringWidth(title, TITLE, 9.6)
        self.line(start, top - 9.8, right - .4, top - 9.8, rule, .65)
        for x, w in panels:
            self.box(x, top, w, bottom - top, fill)
            self.frame(x, top, w, bottom - top)
            if x:
                self.arrow(x - GAP + 2, x - 2, (top + bottom) / 2, accent, .9)

    def caption(self, panel, baseline, text, size=8.6):
        x, w = panel
        assert pdfmetrics.stringWidth(text, TITLE, size) <= w - 7, text
        self.mid(x + w / 2, baseline, text, size, TITLE)

    def city(self, cx, base):
        # A compact skyline combines work, housing and public space.
        self.dot(cx + 29, base - 28, 5.2, "#F3BF63")
        for x, h, w in [(-39, 11, 12), (-27, 20, 12), (4, 25, 14),
                        (25, 15, 9), (34, 10, 7)]:
            self.box(cx + x, base - h, w, h, "#93BCD2")
        for x, w, h, color in [(-31, 11, 17, BLUE), (-18, 13, 28, "#4D95AF"),
                                (-2, 15, 37, NAVY), (15, 10, 21, TEAL)]:
            left = cx + x
            self.box(left, base - h, w, h, color)
            if h > 30:
                self.box(left + 3, base - h - 3.5, w - 6, 3.5, BLUE)
                self.line(left + w / 2, base - h - 3, left + w / 2,
                          base - h - 7.4, NAVY, .9)
            n = 3 if w >= 13 else 2
            for r in range(int((h - 4) // 4)):
                for c in range(n):
                    self.box(left + (c + 1) * w / (n + 1) - .9,
                             base - h + 2.7 + 4 * r, 1.8, 2.1,
                             "#FCD07F" if (c + 3*r + h) % 7 == 0 else "#E1F3F6")
        for dx, radius in ((-39, 4), (-33, 2.8), (31, 4.7), (38.2, 3.6)):
            x = cx + dx
            self.line(x, base, x, base - radius - 2, NAVY, .85)
            self.dot(x, base - radius - 2.1, radius, "#46988E")
        self.line(cx - 47, base, cx + 47, base, NAVY, 1)

    def preparation(self, n, p):
        self.stage(0, "City data, 2024", [DATA], TOP, TOP_END)
        cx = DATA[0] + DATA[1] / 2
        # Scale the skyline independently so the text retains its print size.
        self.pdf.saveState()
        self.pdf.translate(cx, self.height - (TOP + 38))
        self.pdf.scale(.74, .74)
        self.city(0, self.height)
        self.pdf.restoreState()
        self.caption(DATA, TOP + 49.5, f"{n} cities × 72 indicators", 8.25)

        # The gold entries in the example matrix are imputed values.
        # Gray bars are removed during indicator selection.
        palette = ("#ADD2E8", "#76ADCE", "#427EA8", "#174A72", GOLD)
        pattern = ((1, 0, 4, 1, 3), (2, 3, 1, 0, 2), (4, 1, 3, 2, 1),
                   (3, 2, 0, 4, 0), (1, 0, 3, 1, 2))
        cy = TOP + 69.5
        for r, row in enumerate(pattern):
            for c, val in enumerate(row):
                self.box(cx - 36 + 5.3*c, cy - 12.9 + 5.3*r, 4.6, 4.6,
                         palette[val], "#935808" if val == 4 else None, .4)
        self.arrow(cx - 6, cx + 5, cy, BLUE, .9)
        for j, (h, color) in enumerate(zip((16, 24, 19, 12, 21, 15, 25, 13, 20),
                                           (TEAL, BLUE, LIGHT, BLUE, NAVY, LIGHT,
                                            TEAL, LIGHT, BLUE))):
            self.box(cx + 9 + j * 3.35, cy + 12.5 - h, 2.45, h, color)
        self.line(cx + 8, cy + 12.5, cx + 39, cy + 12.5, NAVY, .6)
        self.caption(DATA, TOP_END - 19, "180 values imputed", 8.25)
        self.caption(DATA, TOP_END - 7, f"{p} indicators retained", 8.6)

    def pca(self, points, boundaries):
        # Same principal component axes and base intervals as in Figure 2.
        start, width = COVER
        left, y0, w, h = start + 17, TOP + 12, width - 24, 71
        def x(v): return left + (v + 5) * w / 23
        def y(v): return y0 + (6 - v) * h / 15
        for v in boundaries[0][1:-1]:
            self.line(x(v), y0, x(v), y0 + h, "#79919D", .5)
        for v in boundaries[1][1:-1]:
            self.line(left, y(v), left + w, y(v), "#79919D", .5)
        self.line(left, y0, left, y0 + h, NAVY, .55)
        self.line(left, y0 + h, left + w, y0 + h, NAVY, .55)
        for v in (-5, 0, 5, 10, 15):
            self.mid(x(v), y0 + h + 9.3, str(v), 7.2, TEXT)
        for v in (-8, -4, 0, 4):
            self.label(left - 3, y(v) + 2.3, str(v), 7.2, TEXT, INK, "right")
        self.label(start + 4, TOP + 10, "PC2", 7.2, TITLE)
        self.label(left + w, y0 + h - 3, "PC1", 7.2, TITLE, INK, "right")
        for u, v in points:
            self.dot(x(u), y(v), .79, CITY_ORANGE, CITY_OUTLINE, .13)

    def cluster_counts(self, k):
        colors = {2: MINT, 3: "#5EB8B4", 4: "#24797F", 5: "#0B4059"}
        start, width = COUNTS
        w, h = (width - 26) / 5, 14.25
        x0, y0 = start + 20, TOP + 12
        self.label(start + 3, TOP + 10, "PC2", 7.2, TITLE)
        self.label(start + 3, TOP + 92.3, "PC1", 7.2, TITLE)
        for i in range(1, 6):
            x = x0 + (i - 1) * w
            self.mid(x + w / 2 - .35, TOP + 92.3, str(i), 7.2, TEXT)
            for j in range(1, 6):
                y = y0 + (5 - j) * h
                if i == 1:
                    self.mid(x0 - 5.3, y + h / 2 + 2.2, str(j), 7.2, TEXT)
                n = k[i, j]
                self.box(x, y, w - .7, h - .7, colors[n])
                self.mid(x + w / 2 - .35, y + h / 2 + 2.5, str(n), 8.45,
                         LETTER, contrast_text(colors[n]))
        self.frame(x0, y0, 5 * w - .7, 5 * h - .7)

    def construction(self, points, boundaries, k, nodes, edges):
        self.stage(1, "Adaptive Mapper", [COVER, COUNTS, GRAPH], TOP, TOP_END)
        self.pca(points, boundaries)
        self.cluster_counts(k)
        factor = (GRAPH[1] - 10) / 214
        x0, y0 = GRAPH[0] + 5, TOP + 5
        self.network(x0, y0, factor=factor, labels=False)
        self.line(x0, y0 + 178 * factor, x0 + 214 * factor,
                  y0 + 178 * factor, "#748B9A", .55)
        self.caption(COVER, TOP_END - 7, "Equal-frequency cover")
        self.caption(COUNTS, TOP_END - 7, "Clusters per cell")
        self.caption(GRAPH, TOP_END - 7, f"{nodes} nodes, {edges} edges")

    def overlap(self, sizes, cy):
        # Each square is a city, split vertically for overlapping membership.
        for i, (label, n) in enumerate(zip(("56 only", "Shared", "59 only"), sizes)):
            y = cy + (i - 1) * 19
            self.label(SHARED[0] + 7, y + 2.7, label, 8.3, TITLE)
            for j in range(n):
                x = SHARED[0] + 46 + 10.2 * j
                if i == 1:
                    self.box(x, y - 3.6, 3.6, 7.2, GREEN)
                    self.box(x + 3.6, y - 3.6, 3.6, 7.2, ORANGE)
                else:
                    self.box(x, y - 3.6, 7.2, 7.2, GREEN if i == 0 else ORANGE)
                self.box(x, y - 3.6, 7.2, 7.2, None, INK, .35)
            self.label(sum(SHARED) - 7, y + 2.8, str(n), 8.6, LETTER, INK, "right")

    def interpretation(self, sizes, means):
        self.stage(2, "Identifying an intermediate profile", [PAIR, SHARED, PROFILE], LOWER, HEIGHT)
        cy = LOWER + 41
        cx = PAIR[0] + PAIR[1] / 2
        self.line(cx - 27, cy - 6, cx + 27, cy - 6, "#526C78", 1.7)
        for x, i, val, color in zip((cx - 27, cx + 27), (56, 59), (sizes[0],sizes[2]), (GREEN, ORANGE)):
            self.dot(x, cy - 6, 13, color, INK, .5)
            self.mid(x, cy - 2.5, str(i), 10, LETTER, contrast_text(color))
            self.mid(x, cy + 19, f"n = {val+sizes[1]}", 8.6, TITLE)
        self.overlap(sizes, cy)
        for i,(name,val) in enumerate(zip(("56 only","Shared","59 only"), means)):
            y=cy+(i-1)*19
            x=PROFILE[0]
            self.label(x+7,y+2.7,name,8.3,TITLE)
            w=79*val/200000
            self.box(x+45,y-4,w,8,(GREEN,NAVY,ORANGE)[i],INK,.4)
            self.label(sum(PROFILE)-8,y+2.8,f"{val:,.0f}",8.6,TITLE,INK,"right")
        self.caption(PAIR, HEIGHT - 7, "Overlapping groups")
        self.caption(SHARED, HEIGHT - 7, f"{sizes[1]} of {sum(sizes)} cities shared")
        self.caption(PROFILE, HEIGHT - 7, "Mean GDP per capita (yuan)")


if __name__ == "__main__":
    from adaptive_figures import workflow
    workflow()
