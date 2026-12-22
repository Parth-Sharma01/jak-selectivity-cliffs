"""Convert manuscript_jcamd.md into a pure black-ink Springer/JCAMD Word (.docx)
with real clickable hyperlinks (DOIs, URLs, emails) and embedded 300-DPI figures.
"""
from __future__ import annotations

import re
from pathlib import Path

from docx import Document
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from docx.shared import Inches, Pt, RGBColor

MS_DIR = Path(r"C:\ResearchPaper_JCAMD\manuscript")
BLACK = RGBColor(0x00, 0x00, 0x00)


def set_run_font(
    run,
    name: str = "Times New Roman",
    size_pt: float = 10.5,
    bold: bool = False,
    italic: bool = False,
    underline: bool = False,
) -> None:
    run.font.name = name
    run.font.size = Pt(size_pt)
    run.bold = bold
    run.italic = italic
    run.underline = underline
    run.font.color.rgb = BLACK


def add_hyperlink(paragraph, url: str, text: str, size_pt: float = 10.5) -> None:
    """Insert a clickable Word hyperlink styled in pure black ink."""
    part = paragraph.part
    r_id = part.relate_to(
        url,
        "http://schemas.openxmlformats.org/officeDocument/2006/relationships/hyperlink",
        is_external=True,
    )
    hyperlink = OxmlElement("w:hyperlink")
    hyperlink.set(qn("r:id"), r_id)

    new_run = OxmlElement("w:r")
    rPr = OxmlElement("w:rPr")

    rFonts = OxmlElement("w:rFonts")
    rFonts.set(qn("w:ascii"), "Times New Roman")
    rFonts.set(qn("w:hAnsi"), "Times New Roman")
    rPr.append(rFonts)

    color = OxmlElement("w:color")
    color.set(qn("w:val"), "000000")
    rPr.append(color)

    sz = OxmlElement("w:sz")
    sz.set(qn("w:val"), str(int(size_pt * 2)))
    rPr.append(sz)

    szCs = OxmlElement("w:szCs")
    szCs.set(qn("w:val"), str(int(size_pt * 2)))
    rPr.append(szCs)

    u = OxmlElement("w:u")
    u.set(qn("w:val"), "single")
    rPr.append(u)

    new_run.append(rPr)
    t = OxmlElement("w:t")
    t.text = text
    new_run.append(t)
    hyperlink.append(new_run)
    paragraph._p.append(hyperlink)


TOKEN_RE = re.compile(
    r"(\[[^\]]+\]\(https?://[^\s)]+\)"  # markdown link
    r"|https?://[^\s)>\].,;]+(?:\.[^\s)>\].,;]+)*"  # bare URL
    r"|[A-Za-z0-9._%+-]+@[A-Za-z0-9.-]+\.[A-Za-z]{2,}"  # email
    r"|\*\*.*?\*\*"  # bold
    r"|\*[^*]+?\*"  # italic
    r"|`[^`]+?`)"  # inline code
)


def add_formatted_runs(p, text: str, size_pt: float = 10.5) -> None:
    pos = 0
    for m in TOKEN_RE.finditer(text):
        if m.start() > pos:
            r = p.add_run(text[pos : m.start()])
            set_run_font(r, size_pt=size_pt)
        tok = m.group(0)
        md_link = re.match(r"^\[([^\]]+)\]\((https?://[^\s)]+)\)$", tok)
        if md_link:
            add_hyperlink(p, md_link.group(2), md_link.group(1), size_pt=size_pt)
        elif tok.startswith("http://") or tok.startswith("https://"):
            clean = tok.rstrip(").,;")
            trail = tok[len(clean) :]
            add_hyperlink(p, clean, clean, size_pt=size_pt)
            if trail:
                r = p.add_run(trail)
                set_run_font(r, size_pt=size_pt)
        elif "@" in tok and not tok.startswith("`"):
            add_hyperlink(p, f"mailto:{tok}", tok, size_pt=size_pt)
        elif tok.startswith("**"):
            r = p.add_run(tok[2:-2])
            set_run_font(r, size_pt=size_pt, bold=True)
        elif tok.startswith("*"):
            r = p.add_run(tok[1:-1])
            set_run_font(r, size_pt=size_pt, italic=True)
        elif tok.startswith("`"):
            inner = tok[1:-1]
            if "@" in inner and "." in inner:
                add_hyperlink(p, f"mailto:{inner}", inner, size_pt=size_pt)
            else:
                r = p.add_run(inner)
                set_run_font(r, name="Consolas", size_pt=max(8.5, size_pt - 1.0))
        pos = m.end()
    if pos < len(text):
        r = p.add_run(text[pos:])
        set_run_font(r, size_pt=size_pt)


def build_docx(md_path: Path, out_path: Path) -> None:
    doc = Document()
    for sec in doc.sections:
        sec.top_margin = Inches(0.85)
        sec.bottom_margin = Inches(0.85)
        sec.left_margin = Inches(0.9)
        sec.right_margin = Inches(0.9)

    lines = md_path.read_text(encoding="utf-8").splitlines()
    i = 0
    while i < len(lines):
        line = lines[i].rstrip()
        if not line.strip() or line.strip() == "---":
            i += 1
            continue

        # Image: ![Caption](path)
        m_img = re.match(r"^!\[(.*?)\]\((.*?)\)$", line.strip())
        if m_img:
            cap, rel = m_img.group(1), m_img.group(2)
            img_path = Path(rel) if Path(rel).is_absolute() else (MS_DIR / rel).resolve()
            if img_path.exists() and img_path.suffix.lower() in {".png", ".jpg", ".jpeg"}:
                p_img = doc.add_paragraph()
                p_img.alignment = WD_ALIGN_PARAGRAPH.CENTER
                p_img.paragraph_format.space_before = Pt(8)
                p_img.paragraph_format.space_after = Pt(4)
                p_img.add_run().add_picture(str(img_path), width=Inches(6.5))
                if cap:
                    p_cap = doc.add_paragraph()
                    p_cap.alignment = WD_ALIGN_PARAGRAPH.JUSTIFY
                    p_cap.paragraph_format.space_after = Pt(10)
                    r = p_cap.add_run(cap)
                    set_run_font(r, size_pt=9.2, italic=True)
            i += 1
            continue

        # Table
        if line.strip().startswith("|") and i + 1 < len(lines) and "---" in lines[i + 1]:
            tbl_lines = []
            while i < len(lines) and lines[i].strip().startswith("|"):
                tbl_lines.append(lines[i].strip())
                i += 1
            rows = []
            for tl in tbl_lines:
                if re.match(r"^\|[\s\-:|]+\|$", tl):
                    continue
                cells = [c.strip().replace("\\|", "|") for c in re.split(r"(?<!\\)\|", tl.strip("|"))]
                rows.append(cells)
            if rows:
                ncols = max(len(r) for r in rows)
                table = doc.add_table(rows=len(rows), cols=ncols)
                table.style = "Table Grid"
                for ri, rdata in enumerate(rows):
                    for ci in range(ncols):
                        val = rdata[ci] if ci < len(rdata) else ""
                        cell = table.cell(ri, ci)
                        cell.text = ""
                        cp = cell.paragraphs[0]
                        val_clean = val.replace("**", "")
                        r = cp.add_run(val_clean)
                        set_run_font(r, size_pt=8.5, bold=(ri == 0 or "**" in val))
                doc.add_paragraph()
            continue

        # Headings (all pure black ink)
        if line.startswith("# "):
            p = doc.add_paragraph()
            p.alignment = WD_ALIGN_PARAGRAPH.LEFT
            p.paragraph_format.space_before = Pt(4)
            p.paragraph_format.space_after = Pt(8)
            r = p.add_run(line[2:].strip())
            set_run_font(r, size_pt=15.5, bold=True)
        elif line.startswith("## "):
            p = doc.add_paragraph()
            p.paragraph_format.space_before = Pt(14)
            p.paragraph_format.space_after = Pt(5)
            r = p.add_run(line[3:].strip())
            set_run_font(r, size_pt=12.0, bold=True)
        elif line.startswith("### "):
            p = doc.add_paragraph()
            p.paragraph_format.space_before = Pt(10)
            p.paragraph_format.space_after = Pt(3)
            r = p.add_run(line[4:].strip())
            set_run_font(r, size_pt=10.8, bold=True)
        elif line.startswith("- "):
            p = doc.add_paragraph(style="List Bullet")
            p.paragraph_format.space_after = Pt(2)
            add_formatted_runs(p, line[2:].strip(), size_pt=10.2)
        else:
            p = doc.add_paragraph()
            p.alignment = WD_ALIGN_PARAGRAPH.JUSTIFY
            p.paragraph_format.line_spacing = 1.2
            p.paragraph_format.space_after = Pt(5.5)
            add_formatted_runs(p, line.strip(), size_pt=10.2)
        i += 1

    doc.save(str(out_path))
    print(f"Saved pure black-ink Word manuscript with clickable hyperlinks: {out_path}")


if __name__ == "__main__":
    build_docx(MS_DIR / "manuscript_jcamd.md", MS_DIR / "Sharma_Guleria_JCAMD_2026.docx")
