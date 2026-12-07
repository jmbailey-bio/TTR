"""Compile TTR_Translational_Atlas_Preprint.md into a typeset 300-DPI preprint PDF via Chrome headless."""

import base64
import re
import shutil
import subprocess
import sys
from pathlib import Path

import markdown

BASE_DIR = Path(__file__).resolve().parent
MD_PATH = BASE_DIR / "TTR_Translational_Atlas_Preprint.md"
PDF_PATH = BASE_DIR / "TTR_Translational_Atlas_Preprint.pdf"
TMP_HTML = BASE_DIR / ".cache" / "ttr_manuscript_build.html"
TMP_HTML.parent.mkdir(parents=True, exist_ok=True)

CHROME_CANDIDATES = [
    "/Applications/Google Chrome.app/Contents/MacOS/Google Chrome",
    "/Applications/Chromium.app/Contents/Chromium",
    shutil.which("google-chrome"),
    shutil.which("chromium"),
    shutil.which("chromium-browser"),
]

FIGURE_CAPTIONS = {
    "figures/fig1_ttr_genomics_geo.png": (
        "Figure 1. Human Cardiac Bulk RNA-Seq Fibril Transcriptomics (GSE294021) and CDR-Adjusted Hepatic TTR–UPR Re-Audit (GSE153541). "
        "(A) Median-of-ratios size-factor normalized log<sub>2</sub>(CPM+1) pathway z-score shifts across strictly aligned human cardiac bulk RNA-seq samples (n = 36 GSM records; "
        "12 per cell type across 3 passages) exposed to 2D-seeded WT/V30M/V122I TTR fibrils vs. control, showing passage-consistent endothelial UPR/ER stress "
        "downregulation (Δz = −1.177, passage-adjusted OLS global q<sub>15</sub> = 0.0013*, MWU p = 0.0091) and fibroblast ECM/fibrosis shift "
        "(Δz = +0.531, Welch q<sub>15</sub> = 0.0345*, OLS p = 0.0366†, 3/3 passages concordant), whereas endothelial OXPHOS is null (MWU p = 0.209, OLS p = 0.174). "
        "(B) Independent re-audit of GSE153541 (n = 464/760 QC-passing HLCs from n = 1 biological clone pair): raw single-cell TTR–UPR Spearman coupling "
        "(UNCOR ρ = +0.659 vs. COR +0.284; Fisher z = 5.28, p = 1.31 × 10<sup>−7</sup>) attenuates sharply after cellular-detection-rate (ngenes) partial "
        "Spearman adjustment (UNCOR +0.303 vs. COR +0.216; between-group z = 0.99, p = 0.321, NS)."
    ),
    "figures/fig2_ttr_faers_forensics.png": (
        "Figure 2. Live 2026 OpenFDA FAERS Forensics Across Five Marketed TTR Therapies (23,957 Cohort Reports) and Discontinued Inotersen (25,773 Total). "
        "(A) Mechanism-specific Woolf/Haldane–Anscombe odds ratios (95% CI, log scale; right column = OR; two-sided Fisher exact p-values) across disjoint cohorts, explicitly contrasting "
        "global vs. null ATTR-CM combination retinol signals, non-significant stratified ATTR-CM CNS reporting (OR 1.21, p = 0.350), acoramidis ATTR-CM creatinine/BE-deduplicated AKI "
        "vs. null renal failure (OR 1.44, p = 0.348) and diarrhea (OR 15.80), zero observed thrombocytopenia on disjoint eplontersen vs. inotersen (0/546 vs. 403/1,815; OR 312.23), early hypothesis-generating "
        "acoramidis + warfarin INR elevation (OR 20.56, 0/14 bleeding), full-union tafamidis + rosuvastatin/atorvastatin myopathy vs. pure non-BCRP statins, and null apixaban bleeding. "
        "(B) Mutually exclusive full-union statin arms on tafamidis contrasting pure rhabdomyolysis and composite myopathy/CPK against pure non-BCRP statins "
        "(simvastatin/pravastatin/lovastatin only), non-tafamidis TTR drugs + rosuvastatin, and global FAERS rosuvastatin background. (C) Percentage of FAERS reports missed by openfda.generic_name alone (0–100%)."
    ),
    "figures/fig3_ttr_pdb_2026_sasa.png": (
        "Figure 3. Biological Homotetramer 160-Point Shrake–Rupley Coordinate Ablation and Polar Ser117 vs. Lys15 Anchor Geometry Across Eight Human TTR Structures. "
        "(A) Progressive static ligand burial (bounded 0–100% axis; legend placed cleanly outside bars) from monomer to ASU dimer to full 4-chain biological homotetramer (Site A), "
        "quantifying +33.6 to +44.3 percentage points (pp) partner-dimer occlusion across monovalent benchmarks (89.6%–92.9% buried) and UCL bivalent diacid 9RY5 (96.4% buried, +444.4 Å²); "
        "† marks 5 of 6 audited 2026 PDBs requiring exact P 21 21 2 homotetramer reconstruction. (B) Minimum polar (N/O) H-bond distance to inner Ser117/Ser117′ OG vs. outer Lys15/Lys15′ NZ "
        "separating bilateral polar H-bonds in 4HIQ and 37DK/37DN/37EF (2.66–2.79 Å), unilateral O26 H-bonding (2.71 Å) in the analyzed primary conformer of 9RY5 (host polar O18 = 4.12 Å; host altloc B O18 = 3.08 Å, joint occupancy unresolved), and non-polar halogen contacts in tafamidis (3TCT/9S94/9S95; polar N/O > 8.0 Å)."
    ),
    "figures/fig4_ttr_cns_stabilizer_design.png": (
        "Figure 4. In Silico 2010 Wager CNS MPO v1 Profiling, Anionic Carboxylate Charge-Trap Audit, and rdCoordGen 2D Structures of Benchmarks and Six Achiral Neutral Analogs. "
        "(A) RDKit Crippen cLogP vs. TPSA design space showing the neutral CNS window (cLogP ≤ 3.0, TPSA 40–90 Å², zero carboxylic acids). "
        "(B) Unmodified 2010 Wager CNS MPO v1 desirability (0–6; PMID:22778837), illustrating how raw MPO v1 fails to penalize anionic carboxylates (hatched red: tafamidis 5.08, acoramidis 5.50) "
        "while six achiral, zero-alert, buried-core-intact exit-vector analogs reach scores of 5.55 (TTR-CNS-4) and 5.54 (TTR-CNS-6). "
        "(C) Horizontally aligned rdCoordGen 2D depictions with verified SASA ≥ 9.0 Å² RCSB CCD exit-atom IDs and in silico descriptors (not measured PK, efflux, or potency)."
    ),
}


def img_to_data_uri(rel_path: str) -> str:
    b64 = base64.b64encode((BASE_DIR / rel_path).read_bytes()).decode("ascii")
    return f"data:image/png;base64,{b64}"


def make_figure_html(rel_path: str, max_h_in: float) -> str:
    cap = FIGURE_CAPTIONS[rel_path]
    return (
        f'<figure class="pub-fig">\n'
        f'  <img src="{img_to_data_uri(rel_path)}" style="max-height:{max_h_in}in;" alt="{cap[:60]}" />\n'
        f'  <figcaption>{cap}</figcaption>\n'
        f'</figure>\n'
    )


def inject_figures(html: str) -> str:
    reps = [
        (
            r"<p><em>\(See <strong>Figure 1</strong>, <a[^>]*>fig1_ttr_genomics_geo\.png</a>\.\)</em></p>",
            make_figure_html("figures/fig1_ttr_genomics_geo.png", 3.45),
        ),
        (
            r"<p><em>\(See <strong>Figure 2</strong>, <a[^>]*>fig2_ttr_faers_forensics\.png</a>\.\)</em></p>",
            make_figure_html("figures/fig2_ttr_faers_forensics.png", 3.50),
        ),
        (
            r"<p><em>\(See <strong>Figure 3</strong>, <a[^>]*>fig3_ttr_pdb_2026_sasa\.png</a>\.\)</em></p>",
            make_figure_html("figures/fig3_ttr_pdb_2026_sasa.png", 3.50),
        ),
        (
            r"<p><em>\(See <strong>Figure 4</strong>, <a[^>]*>fig4_ttr_cns_stabilizer_design\.png</a>\.\)</em></p>",
            make_figure_html("figures/fig4_ttr_cns_stabilizer_design.png", 5.05),
        ),
    ]
    for pat, rep in reps:
        html, n = re.subn(pat, rep, html)
        assert n == 1, f"Expected 1 match for {pat}, got {n}"
    return html


def postprocess_html(html: str) -> str:
    # Tag Page 1 metadata header paragraph
    html = re.sub(r"(</h1>\s*)<p>", r'\1<p class="meta-block">', html, count=1)

    # Tag numbered table titles & footnotes
    html = re.sub(r"<p>(<strong>Table \d+\.)", r'<p class="table-title">\1', html)
    html = re.sub(r"<p><em>(Note:|†|\*Raw)", r'<p class="table-footnote"><em>\1', html)

    idx = [0]

    def repl_tbl(_):
        idx[0] += 1
        return f'<table class="tbl tbl-{idx[0]}">'

    html = re.sub(r"<table>", repl_tbl, html)

    # Keep short inline prose <code> pills (<= 16 chars) and DOIs non-wrapping
    def wrap_short_code(m):
        inner = m.group(1)
        if (len(inner) <= 16 or inner.startswith("10.")) and " " not in inner.replace("\u00a0", ""):
            return f'<code class="nowrap">{inner}</code>'
        return f"<code>{inner}</code>"

    html = re.sub(r"<code>([^<]+)</code>", wrap_short_code, html)

    # Prevent mid-range / mid-unit / mid-ID line breaks globally
    html = re.sub(r"\((\d+\.\d+–\d+\.\d+(?:\s*Å)?)\)", r'<span class="ci-nowrap">(\1)</span>', html)
    html = re.sub(r"(\d+\.\d+%–\d+\.\d+%)", r'<span class="ci-nowrap">\1</span>', html)
    html = re.sub(r"(\d+\.\d+–\d+\.\d+\s*Å)", r'<span class="ci-nowrap">\1</span>', html)
    html = re.sub(r"(<code[^>]*>\d{8}</code>–<code[^>]*>\d{8}</code>)", r'<span class="ci-nowrap">\1</span>', html)
    html = re.sub(r"(\d{8}–\d{8})", r'<span class="ci-nowrap">\1</span>', html)
    html = re.sub(r"\b(TTR-CNS-[1-6])\b", r'<span class="ci-nowrap">\1</span>', html)
    return html


CSS = """
@page {
  size: letter;
  margin: 0.50in 0.52in 0.54in 0.52in;
  @bottom-center {
    content: counter(page);
    font-family: -apple-system, BlinkMacSystemFont, "Helvetica Neue", Arial, sans-serif;
    font-size: 8pt;
    color: #64748b;
  }
}
* { box-sizing: border-box; }
body {
  font-family: -apple-system, BlinkMacSystemFont, "Helvetica Neue", "Segoe UI", Arial, sans-serif;
  font-size: 8.65pt;
  line-height: 1.36;
  color: #111827;
  margin: 0;
  padding: 0;
}
h1 {
  font-size: 12.6pt;
  line-height: 1.24;
  color: #0f172a;
  margin: 0 0 7pt 0;
  padding-bottom: 5.5pt;
  border-bottom: 1.5pt solid #1d4ed8;
}
h2 {
  font-size: 10.5pt;
  color: #0f172a;
  margin: 10.5pt 0 4.5pt 0;
  padding-bottom: 2.2pt;
  border-bottom: 0.75pt solid #cbd5e1;
  break-after: avoid;
  page-break-after: avoid;
}
h3 {
  font-size: 9.25pt;
  color: #1e3a8a;
  margin: 8pt 0 3.2pt 0;
  break-after: avoid;
  page-break-after: avoid;
}
p { margin: 0 0 4.8pt 0; text-align: justify; hyphens: auto; }
p.meta-block { text-align: left; hyphens: none; line-height: 1.42; font-size: 8.4pt; }
p.table-title { margin: 8pt 0 2.8pt 0; break-after: avoid; page-break-after: avoid; text-align: left; hyphens: none; }
p.table-footnote { font-size: 7.05pt; line-height: 1.28; color: #334155; text-align: left; hyphens: none; margin: -4.5pt 0 7.5pt 0; }
hr { border: none; border-top: 0.75pt solid #e2e8f0; margin: 7pt 0; }
ul, ol { margin: 2.8pt 0 6pt 0; padding-left: 15.5pt; }
li { margin-bottom: 2.8pt; text-align: left; }
code {
  font-family: "SFMono-Regular", Menlo, Consolas, monospace;
  font-size: 7.1pt;
  background: #f1f5f9;
  padding: 0.3pt 1.6pt;
  border-radius: 2pt;
  color: #0f172a;
  overflow-wrap: anywhere;
  hyphens: none;
}
code.nowrap { white-space: nowrap; overflow-wrap: normal; }
span.ci-nowrap { white-space: nowrap; }
a { color: #1d4ed8; text-decoration: none; hyphens: none; white-space: nowrap; }
table.tbl {
  width: 100%;
  border-collapse: collapse;
  margin: 4pt 0 8.5pt 0;
  font-size: 6.65pt;
  line-height: 1.23;
  table-layout: fixed;
}
table.tbl th {
  background: #f1f5f9;
  color: #0f172a;
  font-weight: 700;
  text-align: left;
  padding: 3.0pt 3.2pt;
  border-top: 1.2pt solid #334155;
  border-bottom: 0.9pt solid #475569;
  vertical-align: bottom;
  overflow-wrap: break-word;
  hyphens: none;
}
table.tbl td {
  padding: 2.5pt 3.2pt;
  border-bottom: 0.5pt solid #cbd5e1;
  vertical-align: top;
  overflow-wrap: anywhere;
  word-break: break-word;
  hyphens: none;
}
table.tbl tr { break-inside: avoid; page-break-inside: avoid; }
table.tbl tbody tr:nth-child(even) { background: #f8fafc; }

/* Table 1: 6 columns (Canonical TTR Variants — Col 1 widened to 13.5%) */
table.tbl-1 th:nth-child(1) { width: 13.5%; }
table.tbl-1 th:nth-child(2) { width: 19.5%; }
table.tbl-1 th:nth-child(3) { width: 10.5%; }
table.tbl-1 th:nth-child(4) { width: 12.0%; }
table.tbl-1 th:nth-child(5) { width: 17.5%; }
table.tbl-1 th:nth-child(6) { width: 27.0%; }

/* Table 2: 7 columns (FAERS Disproportionality Matrix — full unbroken endpoint IDs) */
table.tbl-2 { font-size: 5.75pt; line-height: 1.15; }
table.tbl-2 th, table.tbl-2 td { padding: 1.65pt 2.1pt; }
table.tbl-2 code, table.tbl-2 code.nowrap { font-size: 5.05pt; white-space: normal; overflow-wrap: anywhere; }
table.tbl-2 th:nth-child(1) { width: 12.2%; }
table.tbl-2 th:nth-child(2) { width: 15.8%; }
table.tbl-2 th:nth-child(3) { width: 15.8%; }
table.tbl-2 th:nth-child(4) { width: 22.8%; }
table.tbl-2 th:nth-child(5) { width: 13.4%; }
table.tbl-2 th:nth-child(6) { width: 4.8%; text-align: right; }
table.tbl-2 td:nth-child(6) { text-align: right; white-space: nowrap; }
table.tbl-2 th:nth-child(7) { width: 15.2%; text-align: right; }
table.tbl-2 td:nth-child(7) { text-align: right; }

/* Table 3: 8 columns (PDB SASA Ablation — Col 1 widened to 17.5% for clean dates) */
table.tbl-3 { font-size: 6.05pt; line-height: 1.19; }
table.tbl-3 th, table.tbl-3 td { padding: 2.25pt 2.5pt; }
table.tbl-3 th:nth-child(1) { width: 17.5%; }
table.tbl-3 th:nth-child(2) { width: 13.5%; }
table.tbl-3 th:nth-child(3) { width: 9.5%; }
table.tbl-3 th:nth-child(4) { width: 12.5%; text-align: right; }
table.tbl-3 td:nth-child(4) { text-align: right; white-space: nowrap; }
table.tbl-3 th:nth-child(5) { width: 11.5%; text-align: right; }
table.tbl-3 td:nth-child(5) { text-align: right; white-space: nowrap; }
table.tbl-3 th:nth-child(6) { width: 16.0%; text-align: right; }
table.tbl-3 td:nth-child(6) { text-align: right; }
table.tbl-3 th:nth-child(7) { width: 9.5%; text-align: right; }
table.tbl-3 td:nth-child(7) { text-align: right; white-space: nowrap; }
table.tbl-3 th:nth-child(8) { width: 10.0%; text-align: right; }
table.tbl-3 td:nth-child(8) { text-align: right; white-space: nowrap; }

/* Table 4: 10 columns (RDKit & Wager CNS MPO v1 + Verbatim SMILES — Col 3 widened to 28%) */
table.tbl-4 { font-size: 5.75pt; line-height: 1.18; }
table.tbl-4 th, table.tbl-4 td { padding: 2.0pt 2.2pt; }
table.tbl-4 code { font-size: 4.95pt; padding: 0.2pt 0.7pt; white-space: normal; overflow-wrap: anywhere; }
table.tbl-4 td:nth-child(3) code { word-break: break-all; }
table.tbl-4 th:nth-child(1) { width: 12.5%; }
table.tbl-4 th:nth-child(2) { width: 10.5%; }
table.tbl-4 th:nth-child(3) { width: 28.0%; }
table.tbl-4 th:nth-child(4) { width: 5.2%; text-align: right; }
table.tbl-4 th:nth-child(5) { width: 5.0%; text-align: right; }
table.tbl-4 th:nth-child(6) { width: 5.2%; text-align: right; }
table.tbl-4 th:nth-child(7) { width: 5.0%; text-align: right; }
table.tbl-4 th:nth-child(8) { width: 3.6%; text-align: right; }
table.tbl-4 th:nth-child(9) { width: 5.8%; text-align: right; }
table.tbl-4 th:nth-child(10) { width: 19.2%; }
table.tbl-4 td:nth-child(n+4):nth-child(-n+9) { text-align: right; white-space: nowrap; }

/* Table 5: 3 columns (Code & Data Availability) */
table.tbl-5 { font-size: 6.45pt; }
table.tbl-5 code, table.tbl-5 code.nowrap { font-size: 5.95pt; }
table.tbl-5 th:nth-child(1) { width: 32%; }
table.tbl-5 th:nth-child(2) { width: 55%; }
table.tbl-5 th:nth-child(3) { width: 13%; text-align: center; }
table.tbl-5 td:nth-child(3) { text-align: center; white-space: nowrap; }

figure.pub-fig {
  margin: 6pt 0 8pt 0;
  padding: 4.5pt 5.5pt;
  border: 0.6pt solid #e2e8f0;
  border-radius: 3pt;
  background: #ffffff;
  text-align: center;
  break-inside: avoid;
  page-break-inside: avoid;
}
figure.pub-fig img { max-width: 100%; height: auto; display: block; margin: 0 auto 3.5pt auto; }
figure.pub-fig figcaption { font-size: 7.15pt; line-height: 1.30; color: #334155; text-align: left; hyphens: none; }
"""


def find_chrome() -> str:
    for c in CHROME_CANDIDATES:
        if c and Path(c).exists():
            return str(c)
    raise FileNotFoundError("Google Chrome / Chromium not found.")


def main():
    md_text = MD_PATH.read_text(encoding="utf-8")
    body = markdown.markdown(md_text, extensions=["tables", "fenced_code", "sane_lists"])
    body = inject_figures(body)
    body = postprocess_html(body)
    TMP_HTML.write_text(
        f'<!DOCTYPE html><html lang="en"><head><meta charset="utf-8" />'
        f"<title>TTR Translational Atlas Preprint</title><style>{CSS}</style></head>"
        f"<body>{body}</body></html>",
        encoding="utf-8",
    )
    cmd = [
        find_chrome(),
        "--headless=new",
        "--disable-gpu",
        "--no-sandbox",
        "--no-pdf-header-footer",
        f"--print-to-pdf={PDF_PATH}",
        TMP_HTML.as_uri(),
    ]
    res = subprocess.run(cmd, capture_output=True, text=True)
    if res.returncode != 0 or not PDF_PATH.exists():
        print(res.stdout, res.stderr, file=sys.stderr)
        sys.exit(1)
    print(f"Compiled PDF: {PDF_PATH.name} ({PDF_PATH.stat().st_size // 1024} KB)")


if __name__ == "__main__":
    main()
