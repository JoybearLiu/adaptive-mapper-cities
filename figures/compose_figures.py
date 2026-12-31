"""Common drawing primitives for the Adaptive Mapper figures."""

import os
from pathlib import Path

from PIL import Image, ImageChops
from reportlab import rl_config
from reportlab.lib.colors import HexColor
from reportlab.lib.units import mm
from reportlab.lib.utils import ImageReader
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen.canvas import Canvas


ROOT = Path(__file__).resolve().parent
WIDTH = 157 * mm
INK = "#000000"
WHITE = "#FFFFFF"
RULE = "#B9C6CE"
FRAME_PT = 0.55
MAP_PAD = 2.2
# City observations in the first two principal component panels.
CITY_ORANGE, CITY_OUTLINE = "#ED6217", "#A43A15"
rl_config.useA85 = False


def map_region(source, extent):
    """Discard only the blank outer rows and columns of each map export."""
    region = source.crop(extent).convert("RGB")
    bounds = ImageChops.invert(region).getbbox()
    if not bounds:
        raise ValueError(f"Empty map at {extent}")
    return region.crop(bounds)


def fonts():
    directory = Path(os.environ.get("WINDIR", "/")) / "Fonts"
    if (directory / "seguisb.ttf").exists():
        for name, file in [("Panel", "segoeuib.ttf"), ("Title", "seguisb.ttf"),
                           ("Text", "segoeui.ttf")]:
            pdfmetrics.registerFont(TTFont(name, str(directory / file)))
        return "Panel", "Title", "Text"
    return "Helvetica-Bold", "Helvetica-Bold", "Helvetica"


LETTER, TITLE, TEXT = fonts()


def crop(name, box):
    with Image.open(ROOT / (name + ".png")) as source:
        x, y, r, b = box
        if not (0 <= x < r <= source.width and 0 <= y < b <= source.height):
            raise ValueError(f"Unexpected dimensions for {name}: {source.size}")
        region = source.crop(box)
    if "A" in region.getbands() and region.getextrema()[-1][0] < 255:
        background = Image.new("RGB", region.size, "white")
        background.paste(region, mask=region.getchannel("A"))
        return background
    return region.convert("RGB")


def contrast_text(fill):
    """Return the higher-contrast of black and white for an sRGB fill."""
    rgb = [int(fill[i:i + 2], 16) / 255 for i in (1, 3, 5)]
    linear = [c / 12.92 if c <= .04045 else ((c + .055) / 1.055) ** 2.4 for c in rgb]
    luminance = sum(c * w for c, w in zip(linear, (.2126, .7152, .0722)))
    return INK if (luminance + .05) ** 2 >= .0525 else WHITE


class Plate:
    """Layout coordinates are points from the top left of the printed figure."""

    def __init__(self, name, title, height):
        self.height = height
        self.path = ROOT / (name + ".pdf")
        self.pdf = Canvas(str(self.path), pagesize=(WIDTH, height),
                          pageCompression=1, invariant=1)
        self.pdf.setTitle(title)
        self.pdf.setAuthor("")

    def label(self, x, y, text, size=8.5, font=TEXT, color=INK, align="left"):
        length = pdfmetrics.stringWidth(text, font, size)
        start = x - length * {"left": 0, "center": .5, "right": 1}[align]
        if start < -.01 or start + length > WIDTH + .01:
            raise ValueError(f"Text exceeds page: {text}")
        if color not in (INK, WHITE):
            raise ValueError(f"Expected black or white text: {text}")
        self.pdf.setFillColor(HexColor(color))
        self.pdf.setFont(font, size)
        self.pdf.drawString(start, self.height - y, text)

    def heading(self, x, top, letter, text):
        assert len(letter) == 1 and letter.islower()
        self.label(x, top + 10.6, letter, 13.1, LETTER, "#000000")
        self.label(x + 14, top + 10.6, text, 9.6, TITLE)

    def rule(self, x, y, width):
        self.pdf.setStrokeColor(HexColor(RULE))
        self.pdf.setLineWidth(.45)
        self.pdf.line(x, self.height - y, x + width, self.height - y)

    def framed(self, im, x, top, width, height, dpi=850):
        """Place an undistorted map with a uniform inset inside a black border."""
        scale = min((width - 2 * MAP_PAD) / im.width,
                    (height - 2 * MAP_PAD) / im.height)
        w, h = scale * im.width, scale * im.height
        left, y = x + (width - w) / 2, top + (height - h) / 2
        self.place(im, left, y, w, dpi, render_width=width)
        self.frame(left - MAP_PAD, y - MAP_PAD, w + 2 * MAP_PAD, h + 2 * MAP_PAD)

    def frame(self, x, top, width, height):
        """Keep the entire black keyline inside the panel bounds."""
        self.pdf.saveState()
        self.pdf.setStrokeColorRGB(0, 0, 0)
        self.pdf.setLineWidth(FRAME_PT)
        self.pdf.rect(x + FRAME_PT / 2, self.height - top - height + FRAME_PT / 2,
                      width - FRAME_PT, height - FRAME_PT, stroke=1, fill=0)
        self.pdf.restoreState()

    def place(self, im, x, top, width, dpi=850, *, render_width=None):
        height = width * im.height / im.width
        if min(x, top, WIDTH - x - width, self.height - top - height) < -0.01:
            raise ValueError(f"Image exceeds {self.path.name} bounds")
        # Resample oversized exports only once, at final print size. ReportLab
        # embeds the result with lossless compression, without a JPEG step.
        pixels = round((render_width or width) * dpi / 72) if dpi else im.width
        if im.width > pixels:
            im = im.resize((pixels, round(pixels * im.height / im.width)),
                           Image.Resampling.LANCZOS)
        self.pdf.drawImage(ImageReader(im), x, self.height - top - height,
                           width, height)

    def save(self):
        self.pdf.showPage()
        self.pdf.save()
        print(f"{self.path.name}  {WIDTH/mm:.0f} x {self.height/mm:.1f} mm")


if __name__ == "__main__":
    from runpy import run_path
    run_path(str(ROOT / "adaptive_figures.py"), run_name="__main__")
