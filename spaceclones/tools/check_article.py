"""Check paired outputs of journal_layout.py using the standard library.

Run python tools/check_article.py ARTICLE.pdf ARTICLE.docx [--pages N]
[--figures N] [--ban STRING ...]. Only for trusted local output from this
renderer. Unsupported PDF structures fail closed. No OCR or visual checks.
"""
import argparse
import json
from pathlib import Path
import re
import struct
import xml.etree.ElementTree as ET
import zipfile
import zlib


def require(ok, message):
    if not ok:
        raise ValueError(message)


def fold(text):
    return " ".join(text.split())


def screen(text, banned):
    """Local paths, unfinished copy and optional case-insensitive literals."""
    require(not re.search(r"(?i)(?:file:/|[A-Z]:[\\/](?!/)|/(?:home|users)/|"
                          r"PyCharmProjects|Exp1_Codex|\b(?:TODO|FIXME|TBD)\b)", text),
            "local path, workspace identifier or placeholder found")
    for term in banned:
        require(fold(term).casefold() not in fold(text).casefold(), "prohibited string found")


def objects(raw):
    """Use xref offsets so compressed image/font data cannot mimic objects."""
    end = re.search(rb"startxref\s+(\d+)\s+%%EOF\s*\Z", raw)
    require(raw.startswith(b"%PDF-") and end, "invalid PDF boundaries")
    pos = int(end[1])
    head, trailer = raw[pos:end.start()].split(b"trailer")
    lines = head.strip().splitlines()
    require(lines[0] == b"xref" and lines[1].split() == [b"0", str(len(lines)-2).encode()],
            "unsupported PDF cross-reference table")
    offsets = []
    for i, line in enumerate(lines[3:], 1):
        offset, generation, flag = line.split()
        require(int(generation) == 0 and flag == b"n", "unexpected PDF object generation")
        offsets.append((int(offset), i))
    offsets.sort()
    objs = {}
    for (start, i), (stop, _) in zip(offsets, offsets[1:] + [(pos, 0)]):
        part = raw[start:stop].strip()
        prefix = f"{i} 0 obj\n".encode()
        require(part.startswith(prefix) and part.endswith(b"endobj"), f"bad PDF object {i}")
        objs[i] = part[len(prefix):-6].rstrip()
    return objs, trailer


def ref(data, key):
    item = re.search(rb"/" + key + rb"\s+(\d+) 0 R\b", data)
    require(item, f"missing PDF reference {key.decode()}")
    return int(item[1])


def stream(objs, number):
    head, contents = objs[number].split(b"\nstream\n", 1)
    size = re.search(rb"/Length\s+(\d+)( 0 R)?\b", head)
    length = int(objs[int(size[1])]) if size[2] else int(size[1])
    require(contents[length:].strip() == b"endstream", f"stream length mismatch in {number}")
    if b"/Filter" in head:
        require(b"/Filter /FlateDecode" in head, "unsupported stream filter")
        return zlib.decompress(contents[:length])
    return contents[:length]


def cmap(data):
    """Matplotlib uses both identity and remapped two-byte character IDs."""
    table = {}
    for lo, hi, values in re.findall(rb"<(\w+)>\s*<(\w+)>\s*\[([^]]*)\]", data):
        chars = re.findall(rb"<(\w+)>", values)
        codes = range(int(lo, 16), int(hi, 16)+1)
        require(len(codes) == len(chars), "invalid ToUnicode range")
        for code, char in zip(codes, chars):
            table[code] = bytes.fromhex(char.decode()).decode("utf-16-be")
    require(table, "unsupported ToUnicode encoding")
    return table


LITERAL = rb"\((?:\\(?:\r\n|.)|[^()\\])*\)"
ESCAPES = {b"n": b"\n", b"r": b"\r", b"t": b"\t", b"b": b"\b", b"f": b"\f",
           b"\n": b"", b"\r": b"", b"\r\n": b""}


def literal(token):
    def unescape(match):
        char = match[1]
        if char[0] in b"01234567":
            return bytes([int(char, 8) % 256])
        return ESCAPES.get(char, char)
    return re.sub(rb"\\([0-7]{1,3}|\r\n|.)", unescape, token[1:-1], flags=re.S)


def screen_literals(data, banned):
    for token in re.findall(LITERAL, data, re.S):
        raw = literal(token)
        screen(raw.decode("utf-16" if raw.startswith(b"\xfe\xff") else "latin1"), banned)


TOKEN = re.compile(rb"(?P<font>/F\d+)\s+(?P<size>[\d.]+)\s+Tf|(?P<text>" + LITERAL +
                   rb")|(?P<show>Tj|TJ)|(?:[-+.\d\s\[\]]+|Td)", re.S)


def label(data, fonts):
    """Read one BT/ET label. Font changes within the label are significant."""
    i, font, size = 0, None, None
    result, pending = [], []
    while i < len(data):
        token = TOKEN.match(data, i)
        require(token, "unsupported PDF text operator")
        if token["font"]:
            require(not pending, "unpainted PDF text")
            font = fonts[token["font"]]
            size = float(token["size"])
        elif token["text"]:
            require(font is not None, "missing PDF text font")
            raw = literal(token["text"])
            pending.extend(font[code] for code, in struct.iter_unpack(">H", raw))
        elif token["show"]:
            result.extend(pending)
            pending.clear()
        i = token.end()
    require(result and not pending, "empty or unpainted PDF label")
    return size, fold("".join(result))


def pdf_content(path, banned):
    objs, trailer = objects(path.read_bytes())
    catalog = objs[ref(trailer, b"Root")]
    info = objs[ref(trailer, b"Info")]
    require(not re.search(rb"/(?:Author|Creator)\b", info) and b"/Metadata" not in catalog,
            "PDF author, creator or extra metadata")
    screen_literals(info, banned)
    tree_id = ref(catalog, b"Pages")
    tree = objs[tree_id]
    pages = [int(x) for x in re.findall(rb"(\d+) 0 R", tree)]
    leaf_ids = {i for i, obj in objs.items() if re.match(rb"<<\s*/Type /Page\b", obj)}
    require(pages and len(set(pages)) == len(pages) == int(re.search(rb"/Count (\d+)", tree)[1])
            and leaf_ids == set(pages), "PDF page tree/count mismatch")
    resources = objs[ref(objs[pages[0]], b"Resources")]
    fonts = {}
    for name, font_id in re.findall(rb"(/F\d+) (\d+) 0 R", objs[ref(resources, b"Font")]):
        font = objs[int(font_id)]
        require(b"/Subtype /Type0" in font and b"LastResort" not in font, "unexpected or missing font")
        descendant = objs[int(re.search(rb"/DescendantFonts \[\s*(\d+) 0 R", font)[1])]
        descriptor = objs[ref(descendant, b"FontDescriptor")]
        embedded = stream(objs, ref(descriptor, b"FontFile2"))
        require(embedded.startswith(b"\x00\x01\x00\x00"), "invalid embedded TrueType font")
        fonts[name] = cmap(stream(objs, ref(font, b"ToUnicode")))
    images = dict(re.findall(rb"(/I\d+) (\d+) 0 R", objs[ref(resources, b"XObject")]))
    body, shown = [], []
    lines = 0
    for page, page_id in enumerate(pages, 1):
        leaf = objs[page_id]
        require(ref(leaf, b"Parent") == tree_id and objs[ref(leaf, b"Resources")] == resources,
                "inconsistent PDF page resources")
        screen_literals(objs[ref(leaf, b"Annots")], banned)
        data = stream(objs, ref(leaf, b"Contents"))
        shown.extend(re.findall(rb"(/I\d+)\s+Do\b", data))
        labels = [label(block, fonts) for block in re.findall(rb"(?ms)^BT\n(.*?)^ET$", data)]
        require(len(labels) > 4 and labels[3][1] == str(page), f"PDF page number/order at {page}")
        running = [text for _, text in labels[:3]]
        if page == 1:
            headers = running
            screen(" ".join(headers), banned)
        require(running == headers, f"different PDF running labels on page {page}")
        previous = lines
        for size, text in labels[4:]:
            if size == 7.5:
                lines += 1
                require(text == str(lines), f"PDF line number/order at {lines}")
            else:
                body.append((page, text))
        require(lines > previous, f"unnumbered PDF page {page}")
    require(set(shown) == set(images) and all(b"/Subtype /Image" in objs[int(i)][:120]
            for i in images.values()), "unresolved or unused PDF images")
    return body, len(pages), lines, len(shown)


W = "{http://schemas.openxmlformats.org/wordprocessingml/2006/main}"
R = "{http://schemas.openxmlformats.org/officeDocument/2006/relationships}"
A = "{http://schemas.openxmlformats.org/drawingml/2006/main}"


def relationships(root):
    links = {}
    for link in root:
        key = link.attrib["Id"]
        require(key not in links and "TargetMode" not in link.attrib, "external or duplicate relationship")
        links[key] = (link.attrib["Type"].rsplit("/", 1)[-1], link.attrib["Target"])
    return links


def screen_png(data, banned):
    """Scan ordinary PNG metadata, without interpreting pixel data."""
    require(data.startswith(b"\x89PNG\r\n\x1a\n") and data.endswith(b"IEND\xaeB\x60\x82"),
            "invalid Word PNG")
    offset = 8
    while offset < len(data):
        length, kind = struct.unpack_from(">I4s", data, offset)
        stop = offset + 8 + length
        require(kind != b"eXIf" and stop+4 <= len(data), "unexpected PNG metadata or length")
        if kind in (b"tEXt", b"iTXt", b"zTXt"):
            key, body = data[offset+8:stop].split(b"\0", 1)
            require(key.lower() not in (b"author", b"creator"), "personal image properties")
            if kind == b"iTXt":
                compressed = body[0]
                body = body[2:].split(b"\0", 2)[2]
                screen((zlib.decompress(body) if compressed else body).decode("utf-8"), banned)
            else:
                screen((zlib.decompress(body[1:]) if kind == b"zTXt" else body).decode("latin1"), banned)
        offset = stop + 4


def word_content(path, banned):
    with zipfile.ZipFile(path) as archive:
        names = archive.namelist()
        parts = {name: archive.read(name) for name in names}
        require(len(names) == len(parts), "duplicate DOCX member")
    xml = {}
    for name, data in parts.items():
        if name.endswith((".xml", ".rels")):
            screen(data.decode("utf-8"), banned)
            xml[name] = ET.fromstring(data)
    document = xml["word/document.xml"]
    require(document.tag == W+"document", "invalid Word root")
    body = document.find(W+"body")
    text = [el.text or "" for el in body.iter(W+"t")]
    require(text and body.find(".//"+W+"lnNumType").get(W+"restart") == "continuous",
            "missing Word text or continuous line numbering")
    footer = xml["word/footer1.xml"]
    require(footer.find(".//"+W+"fldSimple").get(W+"instr") == "PAGE", "missing Word page field")
    require(relationships(xml["_rels/.rels"]) == {"main": ("officeDocument", "word/document.xml")},
            "invalid Word package relationship")
    links = relationships(xml["word/_rels/document.xml.rels"])
    foot_id = body.find(".//"+W+"footerReference").get(R+"id")
    require(links.pop(foot_id) == ("footer", "footer1.xml"), "invalid footer relationship")
    types = {x.get("PartName") or x.get("Extension"): x.get("ContentType")
             for x in xml["[Content_Types].xml"]}
    require(types["/word/document.xml"].endswith(".document.main+xml")
            and types["/word/footer1.xml"].endswith(".footer+xml")
            and types["png"] == "image/png", "incorrect DOCX content types")
    drawings = list(body.iter(W+"drawing"))
    expected = {"[Content_Types].xml", "_rels/.rels", "word/document.xml",
                "word/_rels/document.xml.rels", "word/footer1.xml"}
    for i, drawing in enumerate(drawings, 1):
        embed = drawing.find(".//"+A+"blip").get(R+"embed")
        kind, target = links.pop(embed)
        require(kind == "image" and target == f"media/figure{i}.png", "wrong Word image reference")
        name = "word/" + target
        expected.add(name)
        screen_png(parts[name], banned)
    require(not links and set(names) == expected, "unused links or unexpected DOCX parts/metadata")
    return fold(" ".join(text)), len(drawings), len(list(body.iter(W+"tbl")))


def check(pdf, docx, *, pages=None, figures=None, banned=()):
    body, count, lines, shown = pdf_content(Path(pdf), banned)
    text, drawings, tables = word_content(Path(docx), banned)
    require(pages is None or count == pages, "unexpected PDF page count")
    require(shown == drawings and (figures is None or shown == figures), "figure count mismatch")
    screen(text, banned)
    # Every label must consume the next Word characters. A line break may
    # replace a space, or split a long token such as a DOI without a space.
    cursor = 0
    for page, label_text in body:
        require(text.startswith(label_text, cursor),
                f"text mismatch on PDF page {page} at folded Word offset {cursor}")
        cursor += len(label_text)
        if text.startswith(" ", cursor):
            cursor += 1
    require(cursor == len(text), "PDF missing trailing Word text")
    return dict(pages=count, lines=lines, figures=shown, tables=tables, folded_characters=cursor)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("pdf", type=Path)
    parser.add_argument("docx", type=Path)
    parser.add_argument("--pages", type=int)
    parser.add_argument("--figures", type=int)
    parser.add_argument("--ban", dest="banned", action="append", default=[], metavar="STRING")
    args = parser.parse_args()
    try:
        print(json.dumps(check(**vars(args))))
    except (ValueError, KeyError, OSError, ET.ParseError, AttributeError, IndexError,
            zipfile.BadZipFile, zlib.error, struct.error) as error:
        parser.exit(1, f"Article check failed ({type(error).__name__}) {error}\n")


if __name__ == "__main__":
    main()
