"""Use a small synthetic manuscript, without reading any study deliverables."""
from pathlib import Path
import re
import runpy
from tempfile import TemporaryDirectory
from zipfile import ZipFile

from PIL import Image
import pytest

from spaceclones.journal_layout import Block, render_docx, render_pdf


ROOT = Path(__file__).resolve().parents[1]
checker = runpy.run_path(str(ROOT / "tools/check_article.py"))
check = checker["check"]


@pytest.fixture(scope="module")
def article():
    data = ROOT / "data"
    data.mkdir(exist_ok=True)
    with TemporaryDirectory(dir=data) as folder:
        pdf, docx, image = (Path(folder) / f"demo.{ext}" for ext in ("pdf", "docx", "png"))
        Image.new("RGB", (200, 36), "teal").save(image)
        blocks = [
            Block("title", "An α and β comparison — sample (n = 4)"),
            Block("body", "A < B & C ≥ D. Literal \\ and (parentheses)."),
            Block("table", "Table 1. Measure", (("Group", "Value"), ("First", "0.12"))),
            Block("figure", "Figure 1. Illustration.", image=image),
            Block("body", "One two three. " * 310),
            Block("ref", "A reference. https://example.net/" + "abc123/" * 22),
        ]
        audit = render_pdf(blocks, pdf)
        render_docx(blocks, docx)
        yield pdf, docx, audit


def test_article_layout_and_totals(article):
    pdf, docx, audit = article
    result = check(pdf, docx, pages=len(audit), figures=1)
    assert result["lines"] == audit[-1][1] and result["tables"] == 1
    assert result["pages"] > 1
    with pytest.raises(ValueError, match="page count"):
        check(pdf, docx, pages=1)
    with pytest.raises(ValueError, match="figure count"):
        check(pdf, docx, figures=2)
    with pytest.raises(ValueError, match="prohibited"):
        check(pdf, docx, banned=["Illustration"])


def test_table_and_metadata_must_match(article):
    pdf, docx, _ = article
    altered = docx.with_name("altered.docx")
    with ZipFile(docx) as original, ZipFile(altered, "w") as modified:
        for name in original.namelist():
            contents = original.read(name)
            if name == "word/document.xml":
                contents = contents.replace(b"0.12", b"0.21")
            modified.writestr(name, contents)
    with pytest.raises(ValueError, match="text mismatch"):
        check(pdf, altered)
    with ZipFile(altered, "a") as modified:
        modified.writestr("docProps/core.xml", "<creator>private</creator>")
    with pytest.raises(ValueError, match="metadata"):
        check(pdf, altered)
    changed = pdf.with_name("altered.pdf")
    changed.write_bytes(pdf.read_bytes().replace(b"/Producer", b"/Creator ", 1))
    with pytest.raises(ValueError, match="creator"):
        check(changed, docx)
    reordered = re.sub(rb"/Kids \[ (\d+ 0 R) (\d+ 0 R)", rb"/Kids [ \2 \1",
                       pdf.read_bytes(), count=1)
    changed.write_bytes(reordered)
    with pytest.raises(ValueError, match="page number/order"):
        check(changed, docx)


def test_literal_octal_and_multiple_font_shows():
    fonts = {b"/F1": {40: "(", 41: ")"}, b"/F2": {1: "α"}}
    size, text = checker["label"](rb"/F1 8 Tf (\000\() Tj /F2 8 Tf [(\000\001)] TJ "
                                  rb"/F1 8 Tf (\000\)) Tj", fonts)
    assert size == 8 and text == "(α)"
