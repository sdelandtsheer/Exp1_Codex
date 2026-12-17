"""Line-numbered PDF and editable document from identical anonymous blocks."""
from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path
import re
from xml.sax.saxutils import escape
from zipfile import ZipFile, ZIP_DEFLATED

import matplotlib as mpl
from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.figure import Figure
from matplotlib.font_manager import FontProperties
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
from matplotlib.textpath import TextToPath
from PIL import Image


@dataclass(frozen=True)
class Block:
    kind: str
    text: str
    rows: tuple = ()
    image: Path | None = None

    def markdown(self, reports):
        if self.image:
            name = self.image.relative_to(reports.parent).as_posix()
            return f"![{self.text.split('.')[0]}](../{name})\n\n{self.text}"
        if self.rows:
            header = ("---",) * len(self.rows[0])
            return self.text + "\n\n" + "\n".join(
                "| " + " | ".join(row) + " |" for row in [self.rows[0], header, *self.rows[1:]]
            )
        return {"title": "# ", "h2": "## ", "h3": "### "}.get(self.kind, "") + self.text


INK, SOFT, ACCENT, GRID = "#182d39", "#41596b", "#006e70", "#c5d5da"
W, H, LEFT, RIGHT, TOP, BOTTOM = 595, 842, 66, 47, 64, 56
WIDTH = W - LEFT - RIGHT
SIZE = {"title": 20, "h2": 14, "h3": 11.6, "body": 10.4, "ref": 9.2,
        "table": 9.6, "figure": 9.4, "note": 9.4}
HEAD = ("title", "h2", "h3")
MEASURE = TextToPath()


@lru_cache(maxsize=16384)
def measure(word, size, serif=False, bold=False):
    return MEASURE.get_text_width_height_descent(word, font(size, serif, bold), ismath=False)[0]


@lru_cache(maxsize=100)
def font(size, serif=False, bold=False):
    return FontProperties(family="DejaVu Serif" if serif else "DejaVu Sans",
                          size=size, weight="bold" if bold else "normal")


def wrap(text, width, size, serif=False, bold=False):
    def length(s):
        return measure(s, size, serif, bold)

    lines, line = [], ""
    for word in text.split():
        trial = f"{line} {word}" if line else word
        if length(trial) <= width - 2:
            line = trial
            continue
        if line:
            lines.append(line)
        while length(word) > width - 2:
            i = len(word) - 1
            while i > 0 and length(word[:i]) > width - 2:
                i -= 1
            if i < 1:
                raise ValueError(f"No space to set {word}")
            cuts = [j for j in range(i // 2, i + 1) if word[j-1] in "/.-_"]
            j = cuts[-1] if cuts else i
            lines.append(word[:j])
            word = word[j:]
        line = word
    return lines + ([line] if line else [])


def table_layout(rows):
    if any(len(row) != len(rows[0]) for row in rows):
        raise ValueError("Nonrectangular table")
    for size in (9.1, 8.8, 8.5, 8.2, 8.0):
        widths = [max(measure(s, size, False, i == 0) for i, s in enumerate(col)) + 11
                  for col in zip(*rows)]
        if sum(widths) <= WIDTH:
            pad = (WIDTH - sum(widths)) / len(widths)
            return size, [w + pad for w in widths]
    raise ValueError(f"Too wide for page: {rows[0]}")


def layout(block):
    k = block.kind
    size = SIZE[k]
    lines = wrap(block.text, WIDTH, size, k == "body", k in HEAD or k == "table")
    leading = size * (1.3 if k in HEAD else 1.45 if k in ("table", "figure") else
                      1.55 if k == "ref" else 2)
    height = len(lines) * leading
    if block.rows:
        table_layout(block.rows)
        height += len(block.rows) * 19 + 6
    if block.image:
        with Image.open(block.image) as im:
            h = im.height * WIDTH / im.width
        height += min(h, 510) + 10
    return lines, leading, height


class Proof:
    def __init__(self, pdf, proof_dir):
        self.pdf, self.proof_dir = pdf, proof_dir
        self.page = self.line = 0
        self.audit = []
        self.new()

    def label(self, x, y, text, fp, color=INK, align="left", url=None):
        self.fig.text(x/W, 1-y/H, text, va="top", ha=align, color=color,
                      fontproperties=fp, parse_math=False, url=url)

    def rule(self, y, color=GRID):
        self.fig.add_artist(Line2D([LEFT/W, 1-RIGHT/W], [1-y/H]*2,
                            transform=self.fig.transFigure, lw=.7, color=color))

    def new(self):
        self.page += 1
        self.fig = Figure(figsize=(W/72, H/72), dpi=72)
        FigureCanvasAgg(self.fig)
        self.label(LEFT, 29, "RESEARCH ARTICLE", font(8.5, False, True), ACCENT)
        self.label(W-RIGHT, 29, "Spatial transcriptomics   /   Statistical methods",
                   font(8.5), SOFT, "right")
        self.rule(46)
        self.rule(H-43)
        self.label(LEFT, H-33, "Spatial sampling and clonal expression", font(8), SOFT)
        self.label(W-RIGHT, H-34, str(self.page), font(9, False, True), ACCENT, "right")
        self.y = TOP

    def finish(self):
        if self.y > H - BOTTOM + 10:
            raise ValueError(f"Page {self.page} overflows")
        if self.proof_dir:
            self.proof_dir.mkdir(parents=True, exist_ok=True)
            self.fig.savefig(self.proof_dir / f"page-{self.page:02d}.png", dpi=96)
        self.pdf.savefig(self.fig, dpi=300)
        self.audit.append((self.page, self.line, round(self.y - TOP)))
        self.fig.clear()

    def advance(self):
        self.finish()
        self.new()

    def line_number(self):
        self.line += 1
        self.label(LEFT - 13, self.y + 2, str(self.line), font(7.5), "#667c87", "right")

    def chart(self, path, height):
        with Image.open(path) as im:
            width = height * im.width / im.height
            x = LEFT + (WIDTH - width) / 2
            ax = self.fig.add_axes([x/W, 1-(self.y+height)/H, width/W, height/H])
            ax.imshow(im.convert("RGB"), interpolation="lanczos")
            ax.axis("off")
        self.y += height + 10

    def table(self, rows):
        size, widths = table_layout(rows)
        self.y += 6
        for i, row in enumerate(rows):
            x = LEFT
            if not i or not i % 2:
                self.fig.add_artist(Rectangle((x/W, 1-(self.y+19)/H), WIDTH/W, 19/H,
                    transform=self.fig.transFigure, color="#e1eff0" if not i else "#f2f6f7", zorder=-1))
            for j, (s, width) in enumerate(zip(row, widths)):
                self.label(x + (width-5 if j else 5), self.y+4, s, font(size, False, not i),
                           ACCENT if not i else INK, "right" if j else "left")
                x += width
            self.y += 19
        self.rule(self.y)


    def draw(self, blocks):
        formats = [layout(b) for b in blocks]
        for i, b in enumerate(blocks):
            kind = b.kind
            size = SIZE[kind]
            lines, lead, height = formats[i]
            gap = 5 if kind in HEAD and self.y > TOP else 0
            remain = H - BOTTOM - self.y - gap
            reserve = 0
            j = i
            while blocks[j].kind in HEAD and j+1 < len(blocks):
                j += 1
                reserve += (formats[j][2] if blocks[j].kind in (*HEAD, "table", "figure")
                            else min(formats[j][2], 3*formats[j][1])) + 10
            splittable = kind == "body" and len(lines) >= 5
            if (height + reserve > remain and b.image and
                    0 < height-remain < .25*(height - len(lines)*lead - 10)):
                height = remain
            if (height + reserve > remain and
                    (not splittable or remain < 2 * lead)):
                self.advance()
                gap = 0
            self.y += gap
            if b.image:
                self.chart(b.image, height - len(lines)*lead - 10)
            fp = font(size, kind == "body", kind in HEAD or kind == "table")
            color = ACCENT if kind in ("h2", "h3", "table") else SOFT if kind in ("figure", "note") else INK
            normalized = " ".join(b.text.split())
            urls = list(re.finditer(r"https?://\S+", normalized))
            offset = 0
            for n, line in enumerate(lines):
                if self.y+lead > H-BOTTOM or (splittable and n == len(lines)-2 and self.y+2*lead > H-BOTTOM):
                    self.advance()
                self.line_number()
                # Some dataset entries point to several accessions. A URL may
                # also span lines. Only link the corresponding part of the text.
                offset = normalized.index(line, offset)
                links = [u for u in urls if u.start() < offset+len(line) and u.end() > offset]
                url = links[0].group().rstrip(".,") if len(links) == 1 else None
                self.label(LEFT, self.y, line, fp, color, url=url)
                offset += len(line)
                self.y += lead
            if b.rows:
                self.table(b.rows)
            self.y += 9 if kind not in HEAD else 6
        self.finish()


def render_pdf(blocks, destination, proofs=None):
    metadata = dict(Title=blocks[0].text, Author=None, Creator=None, CreationDate=None)
    with mpl.rc_context({"pdf.fonttype": 42, "text.usetex": False}), \
            PdfPages(destination, metadata=metadata) as pdf:
        doc = Proof(pdf, proofs)
        doc.draw(blocks)
        return doc.audit


# Editable Office Open XML, no macros, external links or personal properties.
OFFICE = "http://schemas.openxmlformats.org/officeDocument/2006/relationships"
PACKAGE = "http://schemas.openxmlformats.org/package/2006/relationships"
WORD = "http://schemas.openxmlformats.org/wordprocessingml/2006/main"
DRAW = "http://schemas.openxmlformats.org/drawingml/2006"
MIME = "application/vnd.openxmlformats-officedocument.wordprocessingml"


def para(text, kind, cell=False, keep=False):
    heading = kind in HEAD
    color = (ACCENT if heading or kind == "table" else INK)[1:]
    face = "Times New Roman" if kind == "body" else "Arial"
    size = 17 if cell else 23 if kind == "body" else round(SIZE[kind]*2)
    hold = '<w:keepNext/>' if keep or heading else ""
    bold = '<w:b/>' if heading or kind == "table" else ""
    spacing = 255 if cell else 480
    return (f'<w:p><w:pPr>{hold}<w:widowControl/><w:spacing w:after="110" '
            f'w:line="{spacing}" w:lineRule="auto"/></w:pPr><w:r><w:rPr>'
            f'<w:rFonts w:ascii="{face}" w:hAnsi="{face}"/>{bold}<w:color w:val="{color}"/>'
            f'<w:sz w:val="{size}"/></w:rPr><w:t>{escape(text)}</w:t></w:r></w:p>')


def word_table(rows):
    _, widths = table_layout(rows)
    widths = [int(20*w) for w in widths]
    output = ['<w:tbl><w:tblPr><w:tblW w:w="5000" w:type="pct"/></w:tblPr><w:tblGrid>']
    output.extend(f'<w:gridCol w:w="{w}"/>' for w in widths)
    output.append('</w:tblGrid>')
    for i, row in enumerate(rows):
        header = '<w:tblHeader/>' if not i else ""
        output.append(f'<w:tr><w:trPr><w:cantSplit/>{header}</w:trPr>')
        fill = "DDEEEB" if not i else "F1F6F7" if i % 2 == 0 else "FFFFFF"
        for text, width in zip(row, widths):
            output.append(f'<w:tc><w:tcPr><w:tcW w:w="{width}" w:type="dxa"/>'
                          f'<w:shd w:fill="{fill}"/></w:tcPr>')
            output.append(para(text, "table" if not i else "note", True, i < len(rows)-1))
            output.append('</w:tc>')
        output.append('</w:tr>')
    return "".join(output) + '</w:tbl>'


def drawing(path, i):
    with Image.open(path) as im:
        scale = min(WIDTH / im.width, 480 / im.height)
        x, y = [int(a*scale*12700) for a in im.size]
    return f"""<w:p><w:pPr><w:keepNext/><w:jc w:val="center"/></w:pPr><w:r>
<w:drawing><wp:inline><wp:extent cx="{x}" cy="{y}"/>
<wp:docPr id="{i}" name="Figure {i}"/><a:graphic>
<a:graphicData uri="{DRAW}/picture"><pic:pic>
<pic:nvPicPr><pic:cNvPr id="{i}" name="Figure {i}"/><pic:cNvPicPr/></pic:nvPicPr>
<pic:blipFill><a:blip r:embed="img{i}"/><a:stretch><a:fillRect/></a:stretch></pic:blipFill>
<pic:spPr><a:xfrm><a:off x="0" y="0"/><a:ext cx="{x}" cy="{y}"/></a:xfrm>
<a:prstGeom prst="rect"><a:avLst/></a:prstGeom></pic:spPr>
</pic:pic></a:graphicData></a:graphic></wp:inline></w:drawing></w:r></w:p>"""


def render_docx(blocks, destination):
    with ZipFile(destination, "w", compression=ZIP_DEFLATED) as z:
        z.writestr("[Content_Types].xml", f"""<Types xmlns="http://schemas.openxmlformats.org/package/2006/content-types">
<Default Extension="rels" ContentType="application/vnd.openxmlformats-package.relationships+xml"/>
<Default Extension="xml" ContentType="application/xml"/>
<Default Extension="png" ContentType="image/png"/>
<Override PartName="/word/document.xml" ContentType="{MIME}.document.main+xml"/>
<Override PartName="/word/footer1.xml" ContentType="{MIME}.footer+xml"/></Types>""")
        z.writestr("_rels/.rels", f'<Relationships xmlns="{PACKAGE}"><Relationship Id="main" '
                   f'Type="{OFFICE}/officeDocument" Target="word/document.xml"/></Relationships>')
        z.writestr("word/footer1.xml", f'<w:ftr xmlns:w="{WORD}"><w:p><w:pPr><w:jc w:val="right"/>'
                   '</w:pPr><w:fldSimple w:instr="PAGE"/></w:p></w:ftr>')
        rels = [f'<Relationships xmlns="{PACKAGE}"><Relationship Id="foot" '
                f'Type="{OFFICE}/footer" Target="footer1.xml"/>']
        body = [f'<w:document xmlns:w="{WORD}" xmlns:r="{OFFICE}" xmlns:wp="{DRAW}/wordprocessingDrawing" '
                f'xmlns:a="{DRAW}/main" xmlns:pic="{DRAW}/picture"><w:body>']
        i = 0
        for b in blocks:
            if b.image:
                i += 1
                body.append(drawing(b.image, i))
                z.write(b.image, f"word/media/figure{i}.png")
                rels.append(f'<Relationship Id="img{i}" Type="{OFFICE}/image" Target="media/figure{i}.png"/>')
            body.append(para(b.text, b.kind, keep=bool(b.rows)))
            if b.rows:
                body.append(word_table(b.rows))
        body.append(f"""<w:sectPr><w:footerReference w:type="default" r:id="foot"/>
<w:pgSz w:w="{20*W}" w:h="{20*H}"/><w:pgMar w:top="1250" w:right="{20*RIGHT}"
w:bottom="1250" w:left="{20*LEFT}" w:header="540" w:footer="540" w:gutter="0"/>
<w:lnNumType w:countBy="1" w:restart="continuous"/></w:sectPr></w:body></w:document>""")
        z.writestr("word/_rels/document.xml.rels", "".join(rels) + "</Relationships>")
        z.writestr("word/document.xml", "".join(body))
