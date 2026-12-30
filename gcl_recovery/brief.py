"""Generate the nine-page brief from aggregate results with ReportLab and static fonts."""

import csv
import math
import os
from pathlib import Path

from reportlab.lib.colors import HexColor
from reportlab.lib.utils import simpleSplit
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen import canvas

from .reports import (
    ARTICLE,
    DOI,
    FLUID,
    GEO,
    HOME,
    HORMONE,
    PROTEIN,
    ROOT,
    make_data,
    one,
)

W, H = 612, 792
M, END = 44, 568
TW = END - M
INK = "#142F36"
SOFT = "#415B62"
TEAL = "#00655F"
BLUE = "#365B95"
MINT = "#E2F2EC"
SOFTGRAY = "#F0F4F3"
SAND = "#F9EEE2"
RUST = "#8C411F"
LINE = "#C2D4D1"
WHITE = "#FFFFFF"
DARK = "#103338"
GREEN = "#9AE1CB"
EGGS = HOME.replace("/gcl_recovery/", "/glutathione/") + "results/egg_genes.tsv"


def color(v):
    return HexColor(v)


class Report:
    def __init__(self, dest):
        path = Path(os.environ.get("GCL_FONT_ROOT", "/usr/share/fonts/truetype"))
        for name, font in [
            ("reg", "open-sans/OpenSans-Regular.ttf"),
            ("bold", "open-sans/OpenSans-Bold.ttf"),
            ("serif", "noto/NotoSerif-Regular.ttf"),
        ]:
            pdfmetrics.registerFont(TTFont(name, str(path / font)))
        dest.parent.mkdir(parents=True, exist_ok=True)
        os.environ.setdefault("SOURCE_DATE_EPOCH", "1798588800")
        self.page = canvas.Canvas(
            str(dest), pagesize=(W, H), pageCompression=1, invariant=1
        )
        self.page.setCreator("Endometriosis research | Codex (OpenAI)")
        self.page.setTitle("Do endometriosis lesions rebuild glutathione more slowly?")
        self.page.setAuthor("Codex (OpenAI) | Exploratory research")
        self.page.setSubject(
            "Human GCL data, hormone withdrawal and the limits of inferring recovery"
        )
        self.data = make_data()
        self.checks = []
        self.num = 0

    def rect(self, x, y, w, h, fill, r=5):
        self.page.setFillColor(color(fill))
        self.page.roundRect(x, H - y - h, w, h, r, stroke=0, fill=1)

    def text(self, x, y, t, size=10.8, font="reg", fill=INK, anchor="left"):
        w = pdfmetrics.stringWidth(t, font, size)
        if anchor == "right":
            x -= w
        if anchor == "center":
            x -= w / 2
        if x < M - 0.1 or x + w > END + 0.1 or not 22 < y < H - 18:
            self.checks.append((self.num, t, x, w, y))
        self.page.setFont(font, size)
        self.page.setFillColor(color(fill))
        self.page.drawString(x, H - y, t)
        return x + w

    def rule(self, x, y, end, yy=None, c=LINE, thick=0.7):
        self.page.setLineWidth(thick)
        self.page.setStrokeColor(color(c))
        self.page.line(x, H - y, end, H - (y if yy is None else yy))

    def para(
        self, y, txt, limit, x=M, width=TW, size=10.65, step=15.4, fill=SOFT, font="reg"
    ):
        lines = simpleSplit(txt, font, size, width)
        for t in lines:
            self.text(x, y, t, size, font, fill)
            y += step
        if y - step > limit + 0.01:
            self.checks.append((self.num, txt[:35], y - step, limit))
        return y

    def links(self, y, items, start=M, size=8.6):
        x = start
        for label, url in items:
            b = self.text(x, y, label, size, "bold", TEAL)
            self.page.linkURL(
                url,
                (x, H - y - 3, b, H - y + size + 2),
                relative=0,
                thickness=0,
            )
            self.rule(x, y + 2.7, b, c=TEAL, thick=0.45)
            x = b + 17

    def begin(self, label):
        self.num += 1
        self.page.bookmarkPage(str(self.num))
        self.page.addOutlineEntry(label, str(self.num))
        self.text(M, 33, "ENDOMETRIOSIS    /    GCL AND GLUTATHIONE", 8.6, "bold", TEAL)
        self.text(
            END, 33, "30 DEC 2026    /    " + label.upper(), 8.4, "bold", SOFT, "right"
        )
        self.rule(M, 46, END)
        self.rule(M, 747, END)
        self.text(
            M,
            765,
            "Codex (OpenAI)    /    Exploratory research    /    No independent human review",
            8.15,
            "reg",
            SOFT,
        )
        self.links(765, [("Data and code", HOME + "README.md")], 424, 8.3)
        self.text(END, 765, f"0{self.num}   /   09", 8.5, "bold", TEAL, "right")

    def circle(self, x, y, r, fill):
        self.page.setFillColor(color(fill))
        self.page.circle(x, H - y, r, stroke=0, fill=1)

    def arrow(self, x, y, end, c=TEAL):
        self.rule(x, y, end, c=c, thick=1.5)
        self.rule(end - 5, y - 4, end, y, c, 1.5)
        self.rule(end - 5, y + 4, end, y, c, 1.5)

    def heading(self, y, t, size=22):
        self.text(M, y, t, size, "serif")

    def point(self, y, t, desc, limit, shade=TEAL):
        self.circle(M + 4, y - 4, 3.7, shade)
        self.text(M + 18, y, t, 11.3, "bold", INK)
        self.para(y + 17, desc, limit, M + 18, TW - 18, size=10.45, step=14.6)

    def first(self):
        self.begin("Research question")
        self.rect(M, 62, TW, 184, DARK, 9)
        self.text(
            M + 19, 87, "HUMAN DATA    /    AFTER TREATMENT STOPS", 8.85, "bold", GREEN
        )
        self.text(M + 19, 124, "Do lesion cells take longer", 26, "serif", WHITE)
        self.text(M + 19, 155, "to rebuild glutathione?", 26, "serif", WHITE)
        self.text(
            M + 19,
            184,
            "The evidence cannot tell us yet for either cell type.",
            12.2,
            "bold",
            GREEN,
        )
        self.para(
            205,
            "None of the studies we could verify tracked both new production and replenishment after the same exposure in lesion cells, unaffected uterine cells and healthy ovarian cells.",
            234,
            M + 19,
            TW - 38,
            10.9,
            15.6,
            "#EBF9F4",
        )
        self.heading(283, "The first step in making glutathione", 18.8)
        self.para(
            306,
            "Glutathione helps protect cells against oxidative damage. Glutamate–cysteine ligase (GCL) makes an intermediate. A second enzyme, GSS, adds glycine to finish the molecule.",
            330,
        )
        for x, w, t, tag in [
            (44, 148, "Glutamate + cysteine", "Starting materials"),
            (224, 167, "γ-glutamylcysteine", "GCL product"),
            (423, 145, "Glutathione (GSH)", "Reduced pool"),
        ]:
            self.rect(x, 347, w, 55, MINT if x == 224 else SOFTGRAY)
            self.text(x + w / 2, 369, t, 10.1, "bold", INK, "center")
            self.text(x + w / 2, 387, tag, 9.1, "reg", SOFT, "center")
        for x, label in [(196, "GCL"), (395, "GSS")]:
            self.text(x + 12, 366, label, 8, "bold", TEAL, "center")
            self.arrow(x, 377, x + 24)
        self.para(
            422,
            "Cells can also recycle oxidized glutathione back to GSH. Either route can raise GSH. A higher level alone does not reveal how much the cell made.",
            445,
        )
        self.heading(480, "The two parts of GCL point in different directions", 17.6)
        self.text(
            M,
            502,
            "Whole lesion tissue relative to control uterine lining   /   protein abundance",
            10,
            "bold",
            SOFT,
        )
        r = self.data["studies"]["protein"]["rows"][0]
        for gene, title, x, shade, back in [
            ("GCLC", "Catalytic subunit", M, TEAL, MINT),
            ("GCLM", "Modifier subunit", 312, RUST, SAND),
        ]:
            self.rect(x, 516, 256, 66, back)
            self.text(x + 13, 539, gene, 12, "bold", shade)
            self.text(x + 13, 561, title, 10.1, "reg", INK)
            self.text(x + 241, 558, f"{r[gene]:.3f}×", 22, "serif", shade, "right")
        self.para(
            603,
            "GCLC catalyzes the reaction. GCLM can increase its activity. The balance depends on how the proteins assemble, the substrates available and other factors. The protein estimates come from a public transcription. We could not verify the original workbook or individual measurements.",
            636,
            size=10.35,
            step=14.8,
        )
        self.rule(M, 650, END)
        self.para(
            670,
            "An earlier human study reported lower GCL protein in both stromal support cells and gland-lining epithelial cells from lesions. The accessible abstract leaves the subunit unspecified. Neither study measured how quickly those cells replenished glutathione.",
            706,
            size=10.45,
            step=15,
            fill=INK,
        )
        self.links(
            728,
            [
                ("Purified human cells", ARTICLE),
                ("Whole-tissue table", PROTEIN),
                ("GCL biochemistry", DOI + "10.1021/bi200708w"),
                ("Source coverage", HOME + "SOURCES.md"),
            ],
        )
        self.page.showPage()

    def timed(self):
        self.begin("Uterine timing")
        self.heading(85, "A fall from a high starting point")
        self.para(
            111,
            "In six human uterine epithelial organoid lines, RNA for both parts of GCL declined after hormone withdrawal. The same experiment looks different when we compare with parallel cultures that had no added hormones.",
            150,
            size=11.2,
            step=16.3,
            fill=INK,
        )
        self.text(M, 179, "GCLC RNA    /    THREE REFERENCES", 9.2, "bold", TEAL)
        self.text(
            END,
            179,
            "Each plot uses the same vertical scale",
            9.1,
            "reg",
            SOFT,
            "right",
        )
        d = self.data["organoid"]
        for x, key, label in [
            (M, "stage", "vs before withdrawal"),
            (M + 177, "early", "vs before differentiation"),
            (M + 354, "parallel", "vs parallel cultures"),
        ]:
            self.rect(x, 191, 170, 185, SOFTGRAY)
            self.text(x + 9, 212, label, 9.25, "bold")
            left = x + 22
            end = x + 163

            def y(v):
                return 346 - 35 * v

            for tick in [0, 1, 2, 3]:
                self.rule(
                    left,
                    y(tick),
                    end,
                    c=SOFT if tick == 1 else LINE,
                    thick=0.8 if tick == 1 else 0.5,
                )
                self.text(left - 6, y(tick) + 3, f"{tick}×", 8.2, "reg", SOFT, "right")
            for i, (stage, val) in enumerate(
                zip(["Before", "24 h", "48 h"], d["GCLC"][key], strict=True)
            ):
                cx = left + (end - left) * (i + 0.5) / 3
                if val is None:
                    self.text(cx, 289, "Unavailable", 7.4, "bold", RUST, "center")
                else:
                    self.rect(
                        cx - 13, y(val), 26, 346 - y(val), TEAL if i else "#577476", 1
                    )
                    self.rect(cx - 16, y(val) - 14.5, 32, 11.2, SOFTGRAY, 0)
                    self.text(cx, y(val) - 6, f"{val:.3f}×", 8.2, "bold", INK, "center")
                self.text(cx, 365, stage, 8.75, "bold", SOFT, "center")
        self.para(
            397,
            "“Before” marks the last stage before withdrawal. Relative to the earlier stage before differentiation, GCLC was 23% lower and GCLM was 13% higher at 48 hours. Both exceeded the parallel estimates. These RNA levels cannot tell us whether GSH rose or fell.",
            429,
            size=10.55,
            step=14.9,
        )
        self.heading(463, "Where the rest of the pathway fits", 17.4)
        centers = [M, 245, 308, 375, 447, 509, END - 5]
        for i, title in enumerate(
            [
                "RNA and role",
                "24 h / prior",
                "48 h / prior",
                "48 h / early",
                "48 h / parallel",
                "Change¹",
                "Adj. p¹",
            ]
        ):
            self.text(
                centers[i], 489, title, 8.2, "bold", SOFT, "right" if i else "left"
            )
        self.rule(M, 497, END)
        for j, (g, z) in enumerate(d.items()):
            y0 = 515 + 23 * j
            if j < 2:
                self.rect(M, y0 - 14, TW, 21, MINT, 1)
            self.text(M + 4, y0, g, 9.35, "bold", TEAL if j < 2 else INK)
            self.text(M + 44, y0, z["name"], 8.65, "reg", INK)
            for x, v in zip(
                centers[1:-1],
                [*z["stage"][1:], z["early"][2], z["parallel"][2], z["change"]],
                strict=True,
            ):
                self.text(x, y0, f"{v:.3f}×", 9.35, "reg", INK, "right")
            self.text(centers[-1], y0, f"{z['q']:.3g}", 9.35, "reg", INK, "right")
        self.rule(M, 618, END)
        self.para(
            635,
            "¹ Change compares the 48-hour fold change on the hormone schedule with the parallel fold change. Adjusted p values apply only to that comparison across 17,438 genes. Earlier-stage ratios use a separate fit. No direct test of the final level was available.",
            664,
            size=9.3,
            step=13.1,
        )
        self.rect(M, 674, TW, 36, SAND)
        self.para(
            689,
            "The study modeled menstruation. It did not test recovery after ferroptotic stress. We could not confirm that the donors were free of endometriosis.",
            704,
            M + 10,
            TW - 20,
            9.5,
            13.2,
            RUST,
            "bold",
        )
        self.links(
            728,
            [
                ("Nikolakopoulou et al. (2026)", HORMONE),
                ("Three references", HOME + "results/epi_reference.tsv"),
                ("Parallel model", HOME + "results/organoid_control.tsv"),
                ("Calculation", HOME + "REPRODUCTIVE.md"),
            ],
        )
        self.page.showPage()

    def intervals(self, entries, y0, gap, columns, log_range=2):
        left, right = columns

        def scale(v):
            return (right + left) / 2 + (right - left) * math.log2(v) / (2 * log_range)

        low = y0 + gap * (len(entries) - 1) + 12
        for n in range(-log_range, log_range + 1):
            x = scale(2**n)
            self.page.setDash([3, 2] if n == 0 else [])
            self.rule(
                x, y0 - 13, x, low, SOFT if n == 0 else LINE, 0.9 if n == 0 else 0.55
            )
            self.page.setDash([])
            self.text(
                x,
                low + 15,
                {-2: "¼×", -1: "½×", 0: "1×", 1: "2×", 2: "4×"}[n],
                8.6,
                "bold" if n == 0 else "reg",
                SOFT,
                "center",
            )
        for j, (name, z, bands, shade) in enumerate(entries):
            cx = scale(z)
            y = y0 + gap * j
            lo, hi = bands
            self.text(M, y + 3, name, 9.7, "bold", INK)
            self.rule(scale(lo), y, scale(hi), c=shade, thick=2.1)
            for v in [lo, hi]:
                x = scale(v)
                self.rule(x, y - 3.8, x, y + 3.8, shade, 1.3)
            if shade == TEAL:
                self.circle(cx, y, 4.6, shade)
            else:
                self.rect(cx - 4.3, y - 4.3, 8.6, 8.6, shade, 0)
            self.text(484, y + 3, f"{z:.3f}×", 9.8, "bold", shade, "right")
            self.text(END, y + 3, f"{lo:.3f}–{hi:.3f}", 9.3, "reg", SOFT, "right")

    def lesion(self):
        self.begin("Lesion cells")
        self.heading(85, "What changes when we separate the cells?", 20.85)
        self.para(
            111,
            "One study compared peritoneal lesions with uterine lining from the same people. In each cell type, the average GCLC RNA estimate was close to 1. The data remain compatible with meaningful differences in either direction.",
            150,
            size=11.1,
            step=16.2,
            fill=INK,
        )
        self.text(
            M,
            175,
            "PERITONEAL LESION / OWN UTERINE LINING    ·    RNA",
            9.15,
            "bold",
            TEAL,
        )
        self.text(484, 175, "Estimate", 8.7, "bold", SOFT, "right")
        self.text(END, 175, "Range", 8.7, "bold", SOFT, "right")
        self.rule(M, 184, END)
        entries = []
        for i, cell in enumerate(self.data["studies"]["donors"]["rows"]):
            for j, (g, shade) in enumerate([("GCLC", TEAL), ("GCLM", RUST)]):
                entries.append(
                    (
                        ["Stroma", "Glands"][i] + "   /   " + g,
                        cell[g],
                        cell["bands"][j],
                        shade,
                    )
                )
        self.intervals(entries, 205, 26, (174, 416))
        self.para(
            334,
            "Log scale. There were eight stromal pairs and seven epithelial pairs, with seven people in both groups. The ranges are conservative sensitivity estimates from the published model statistics. All include 1. The uterine samples came from people with endometriosis.",
            367,
            size=10.15,
            step=14.6,
        )
        self.heading(405, "The mix of cells can shift the result", 18.3)
        self.para(
            429,
            "In the same study, we compared pooled lesion cells with uterine cells from unrelated controls. We then recalculated each mean using the same proportions of gland and stromal cells as in the control sample.",
            465,
        )
        self.rect(M, 478, TW, 96, SOFTGRAY)
        for label, x in [
            ("GCLC RNA", M + 12),
            ("As captured", 217),
            ("Control mix¹", 337),
            ("Lesion gland cells", END - 12),
        ]:
            self.text(
                x, 498, label, 9.05, "bold", SOFT, "left" if x == M + 12 else "right"
            )
        self.rule(M + 12, 506, END - 12)
        for i, (id, label) in enumerate([("EcP", "Peritoneal"), ("EcO", "Ovarian")]):
            z = self.data["mixing"][id]["GCLC"]
            y = 529 + 27 * i
            self.text(M + 12, y, label, 10.6, "bold", INK)
            self.text(217, y, f"{z['observed_ratio']:.3f}×", 11.1, "reg", INK, "right")
            self.arrow(234, y - 4, 260)
            self.text(
                337,
                y,
                f"{z['fixed_reference_weights_ratio']:.3f}×",
                11.15,
                "bold",
                TEAL,
                "right",
            )
            self.text(
                END - 12,
                y,
                f"{int(z['Epithelial']['test_cells']):,}",
                10.75,
                "bold",
                RUST if i else INK,
                "right",
            )
        self.para(
            594,
            "¹ Both groups use the control proportions. This is a sensitivity check using captured cells. It cannot recover true tissue proportions or adjust the separate protein study. Only 30 ovarian lesion epithelial cells contributed to the ovarian calculation.",
            630,
            size=10.15,
            step=14.7,
        )
        phase = self.data["studies"]["phase"]["rows"][0]
        self.rule(M, 641, END)
        self.point(
            663,
            "Menstrual phase can produce a similar pattern",
            f"In uterine samples without reported pelvic pathology, secretory versus proliferative tissue had {phase['GCLC']:.3f}× the GCLC RNA and {phase['GCLM']:.3f}× the GCLM RNA. Different people supplied the two phases.",
            712,
            RUST,
        )
        self.links(
            728,
            [
                ("GSE179640", GEO + "GSE179640"),
                ("Matched estimates", HOME + "results/cell_subunits.tsv"),
                ("Cell proportions", HOME + "results/mixing.tsv"),
                ("Phase comparison", HOME + "results/cycle_controls.tsv"),
            ],
        )
        self.page.showPage()

    def detection(self):
        self.begin("Donor comparisons")
        self.heading(85, "More frequent detection, lower RNA signal", 20.8)
        self.para(
            111,
            "In a second analysis of the same study, both peritoneal lesion cell classes had lower average GCLC signal than unrelated uterine controls. A larger share of cells registered GCLC. Each detection accounted for less signal on average.",
            148,
            size=11.1,
            step=16.2,
            fill=INK,
        )
        d = self.data["donors"]
        self.text(
            M,
            173,
            "PERITONEAL LESIONS    /    GCLC RNA BY REFERENCE",
            9.15,
            "bold",
            TEAL,
        )
        self.rect(M, 185, TW, 201, SOFTGRAY, 6)
        cols = [M + 11, 222, 366, 466, END - 11]
        for i, (x, label) in enumerate(
            zip(
                cols,
                [
                    "Reference tissue",
                    "Cell class",
                    "Detected¹",
                    "Per detection²",
                    "Mean signal",
                ],
                strict=True,
            )
        ):
            self.text(x, 204, label, 8.75, "bold", SOFT, "left" if i < 2 else "right")
        self.rule(M + 11, 214, END - 11)
        for j, (ref, label) in enumerate(d["refs"].items()):
            y = 232 + 55 * j
            if j:
                self.rule(M + 11, y - 17, END - 11)
            self.text(cols[0], y, label, 10, "bold", INK)
            self.text(
                cols[0],
                y + 21,
                ["3 control donors", "9 affected donors", "6 affected donors³"][j],
                9,
                "reg",
                SOFT,
            )
            for i, (kind, row) in enumerate(d["sites"]["EcP"][ref]["GCLC"].items()):
                yy = y + i * 21
                self.text(cols[1], yy, kind, 10)
                for k, key in enumerate(
                    ["detection_ratio", "per_detection_ratio", "mean_ratio"]
                ):
                    self.text(
                        cols[2 + k],
                        yy,
                        f"{row[key]:.3f}×",
                        10.7,
                        "bold" if k == 1 else "reg",
                        TEAL if k == 1 else INK,
                        "right",
                    )
        self.para(
            406,
            "¹ Ratio of the fractions of cells with detectable RNA.   ² Mean signal divided by that fraction. Multiply the two ratios to get the mean ratio, before rounding.   ³ Five contributed adjacent epithelial cells.",
            437,
            size=9.9,
            step=14.0,
        )
        self.para(
            455,
            "Against nearby peritoneum the epithelial signal per detection was nearly equal. Adjacent tissue and affected lining came from people with endometriosis. Sequencing depth and cell composition also affect these values. No row measures enzyme activity.",
            490,
            size=10.55,
            step=15.2,
        )
        self.rect(M, 508, TW, 105, MINT)
        self.text(
            M + 13, 531, "What happened in the same seven people?", 13.1, "bold", TEAL
        )
        self.para(
            552,
            "Seven people contributed both cell classes from peritoneal lesions and their own uterine lining. The pooled counts permit all seven to have lower GCLC detection in both lesion classes. They also permit all seven to have higher detection in both. Neither pattern was observed directly.",
            601,
            M + 13,
            TW - 26,
            size=10.65,
            step=15,
            fill=INK,
        )
        lo, hi = [
            d["limits"]["Stromal"][f"difference_{k}"] * 100 for k in ["low", "high"]
        ]
        self.point(
            641,
            "Why the number of cells can mislead",
            f"Giving each person equal weight, stromal GCLC detection in peritoneal lesions could be {abs(lo):.1f} percentage points below or {hi:.1f} points above the unrelated control average. These are limits from the counts. They do not estimate sampling error or recovery rates.",
            707,
            RUST,
        )
        self.links(
            728,
            [
                ("Donor analysis", HOME + "DONORS.md"),
                ("RNA estimates", HOME + "results/donor_site.tsv"),
                ("Paired checks", HOME + "results/donor_pair_directions.tsv"),
                ("Bounds", HOME + "results/donor_bounds.tsv"),
                ("Verification", HOME + "verify_donors.py"),
            ],
        )
        self.page.showPage()

    def ovary(self):
        self.begin("Ovarian evidence")
        self.heading(85, "A possible trace in fluid around the egg")
        self.para(
            111,
            "One signal in human follicular fluid was tentatively assigned to γ-glutamylcysteine, the product of GCL. The measured mass fits, but it cannot verify the molecule’s identity. The signal came from fluid collected at egg retrieval.",
            150,
            size=11.1,
            step=16.2,
            fill=INK,
        )
        self.text(
            M, 176, "OVARIAN ENDOMETRIOSIS / INFERTILITY CONTROLS", 9.1, "bold", TEAL
        )
        self.text(484, 176, "Ratio", 8.7, "bold", SOFT, "right")
        self.text(END, 176, "95% interval", 8.7, "bold", SOFT, "right")
        self.rule(M, 185, END)
        entries = []
        for name, z in zip(
            ["Reported scale", "Median-ratio scaling", "Total scaling"],
            self.data["fluid"],
            strict=True,
        ):
            entries.append(
                (name, z["geometric_ratio"], (z["welch_low"], z["welch_high"]), TEAL)
            )
        self.intervals(entries, 208, 33, (183, 417))
        self.para(
            325,
            "These are three analyses of the same 19 case and 23 control profiles. The controls were in fertility care for male or tubal factors. Approximate Welch intervals for geometric mean ratios assume independent profiles. The horizontal scale is logarithmic.",
            359,
            size=10.3,
            step=14.8,
        )
        z = self.data["fluid"][0]
        self.rect(M, 377, TW, 79, SAND)
        self.text(
            M + 13,
            398,
            "The uncertainty is large enough to change the interpretation.",
            11,
            "bold",
            RUST,
        )
        self.para(
            418,
            f"The unscaled interval spans {z['welch_low']:.2f}× to {z['welch_high']:.2f}×. In each group, the two largest values account for nearly half the signal. The ratio is {z['median_ratio']:.2f}× for medians and {z['arithmetic_ratio']:.2f}× for arithmetic means. We cannot infer equivalence.",
            449,
            M + 13,
            TW - 26,
            10.3,
            14.3,
            INK,
        )
        self.heading(494, "What the ovarian cells themselves show", 18.35)
        gr = one("ovarian_coverage", cell="granulosa", minimum_profiles=10)
        st = one("ovarian_coverage", cell="stroma", minimum_profiles=10)
        self.point(
            522,
            "Ovarian atlas  /  RNA",
            f"Both genes had positive average RNA in {gr['both_positive_means']} of {gr['donor_codes']} granulosa and {st['both_positive_means']} of {st['donor_codes']} stromal donor codes. A positive group mean does not establish that both proteins occur in every cell.",
            574,
        )
        with (ROOT.parent / "glutathione" / "results" / "egg_genes.tsv").open(
            encoding="utf8", newline=""
        ) as f:
            eggs = {
                (r["stage"], r["gene"]): r
                for r in csv.DictReader(f, delimiter="\t")
                if r["subset"] == "author analysis"
            }

        def count(key):
            r = eggs[key, "GCLC"]
            if eggs[key, "GCLM"]["present_in_matrix"] != "False":
                raise ValueError("Recheck oocyte matrix")
            return f"{r['eggs_with_values']} of {r['n_eggs']}"

        self.point(
            594,
            "Human eggs  /  protein coverage",
            f"GCLC had values in {count('GV')} immature eggs and {count('IVO-MII')} eggs matured in vivo in the retained analysis. GCLM was missing from that matrix. Its absence from the file is inconclusive.",
            644,
        )
        self.rule(M, 655, END)
        self.para(
            675,
            "None of 626 listed fluid signals matched the tested ion masses for GSH or its oxidized form. We cannot rule out their presence in the samples. The data leave recovery, ovarian reserve, egg competence and fertility unresolved.",
            710,
            size=10.85,
            step=15.2,
            fill=INK,
        )
        self.links(
            728,
            [
                ("MTBLS8621", FLUID),
                ("Mass checks", HOME + "results/ion_check.tsv"),
                ("Fluid results", HOME + "results/fluid_product.tsv"),
                ("Ovarian cells", HOME + "results/ovarian_coverage.tsv"),
                ("Human eggs", EGGS),
            ],
        )
        self.page.showPage()

    def validation(self):
        self.begin("Checking assumptions")
        self.heading(85, "Does the protein pattern predict less GSH?", 20.65)
        d = self.data["pool"]
        z = d["rows"][0]
        self.para(
            110,
            f"We matched both proteins and reduced glutathione in {d['matched']} human cancer cell lines to check an assumption. Within each of {d['groups']} cancer lineages with at least five lines, how often did the line with less GCLC have less GSH?",
            146,
            size=11.05,
            step=16.2,
            fill=INK,
        )
        self.rect(M, 163, TW, 172, SOFTGRAY)
        self.text(M + 12, 184, "BASELINE PROTEIN COMPARISON", 8.6, "bold", SOFT)
        self.text(END - 94, 184, "Pairs", 9.15, "bold", SOFT, "right")
        self.text(END - 14, 184, "Lower GSH", 9.15, "bold", SOFT, "right")
        left, right = M + 163, END - 155
        for i in range(5):
            x = left + (right - left) * i / 4
            self.rule(
                x, 201, x, 304, c=SOFT if i == 2 else LINE, thick=1 if i == 2 else 0.6
            )
            self.text(x, 321, str(25 * i) + "%", 8.35, "reg", SOFT, "center")
        for i, r in enumerate(d["rows"]):
            y = 218 + i * 35
            rate = r["equal_lineage_fraction"]
            x = left + (right - left) * rate
            col = TEAL if not i else SOFT
            self.text(M + 12, y, r["name"], 9.5, "bold" if not i else "reg", INK)
            self.text(END - 94, y, f"{r['pairs']:,.0f}", 10, "reg", INK, "right")
            self.text(END - 14, y, f"{rate:.1%}", 11.4, "bold", col, "right")
            self.rule(left, y - 4, x, c=col, thick=3.5)
            self.circle(x, y - 4, 4.2, col)
        lo, hi = d["range"]
        self.para(
            355,
            f"When GCLC was lower and GCLM higher, the fraction was {z['equal_lineage_fraction']:.1%} with equal weight for each lineage. The 95% range from resampling lineages was {lo:.1%} to {hi:.1%}. Counting every pair equally gave {z['lower']:,.0f} of {z['pairs']:,.0f} ({z['pair_weighted_fraction']:.1%}). Pairs share cell lines, and the middle row includes both other comparisons.",
            403,
            size=10.4,
            step=14.8,
        )
        self.para(
            423,
            f"A model using both protein ranks and trained on other lineages ordered {d['model']['equal_lineage_fraction']:.1%} of the opposing pairs correctly with equal lineage weights. Wider GCLC rank gaps showed more agreement in a sparse subset. Cancer cell lines cannot estimate recovery in lesions or healthy tissues.",
            470,
            size=10.4,
            step=14.8,
        )
        self.heading(511, "Uterine cells also change with context", 18.65)
        a, b = self.data["states"]["ciliated"][:2]
        self.point(
            539,
            "Epithelial states  /  85,628 cells from three donor codes",
            f"The ciliated share fell from about {a['approx_pooled_percent']:.0f}% at 48 h of hormone withdrawal to {b['approx_pooled_percent']:.1f}% after the next breakdown step. Passage status changed too. This series starts too late to explain the initial RNA fall and does not follow individual cells.",
            604,
        )
        u, v = self.data["studies"]["lining"]["rows"]
        self.point(
            630,
            "Uterine stroma  /  two separate donor comparisons",
            f"GCLC RNA in early decidualized stromal cells was {u['GCLC']:.3f}× and {v['GCLC']:.3f}× the control groups’ levels in two studies of endometriosis. Both 95% intervals span 1. The cell label does not establish when the sample was taken. These estimates have no withdrawal times.",
            698,
        )
        self.links(
            728,
            [
                ("Protein and GSH", HOME + "POOL.md"),
                ("Ordering model", HOME + "results/pool_ranks.tsv"),
                ("Cell states", HOME + "REFERENCES.md"),
                ("Uterine stroma", HOME + "results/state_lining.tsv"),
                ("Abundances", HOME + "results/epi_composition.tsv"),
            ],
        )
        self.page.showPage()

    def profiles(self):
        self.begin("Synthesis and recycling")
        self.heading(86, "Do the cells share an RNA pattern?", 21.3)
        self.para(
            113,
            "GSR helps recycle glutathione. GCLC and GSS help make it. We compared GSR RNA with the geometric mean of GCLC and GSS in peritoneal lesions and each donor’s uterine lining. A ratio above 1 means GSR was relatively higher in lesions. Either side of the ratio can change.",
            163,
        )
        profiles = self.data["profiles"]
        paired = profiles["comparisons"]["paired"]["values"]
        self.text(M, 184, "Relative GSR expression", 10.7, "bold", INK)
        self.text(291, 184, "Lesion vs own lining", 9.2, "bold", SOFT, "center")
        self.text(484, 184, "Estimate", 9.2, "bold", SOFT, "right")
        self.text(END, 184, "Range", 9.2, "bold", SOFT, "right")
        self.rule(M, 193, END)
        points = []
        for label, cell, tint in [
            ("Stromal · 8 pairs", "Stromal", TEAL),
            ("Epithelial · 7 pairs", "Epithelial", RUST),
        ]:
            v = paired[cell]
            points.append(
                (label, v["relative_two"], v["uncertainty"]["relative_two"], tint)
            )
        self.intervals(points, 215, 30, (161, 421))
        self.para(
            296,
            "The points fall on opposite sides of 1, even when GCLM is included in the synthesis genes. Both conservative uncertainty ranges include 1. This does not establish a difference between cell types. The lining came from people with endometriosis. The axis is logarithmic.",
            335,
            size=10.1,
            step=14.2,
        )
        self.rule(M, 349, END)
        self.heading(381, "Could four more profiles change the result?", 17.6)
        self.para(
            406,
            "In a separate ovarian lesion study, seven of 11 protein sample labels matched RNA profiles. Suppose four more RNA values could fall anywhere, with all original values and normalization fixed. The new median would lie between the second and sixth of the seven observed values.",
            454,
            size=10.5,
            step=14.8,
        )
        self.rect(M, 458, TW, 116, SOFTGRAY)
        for x, label in [
            (M + 12, "GCLC in mixed tissue"),
            (312, "Observed"),
            (432, "Possible range"),
            (END - 12, "CPM check"),
        ]:
            self.text(
                x, 479, label, 9.1, "bold", SOFT, "left" if x == M + 12 else "right"
            )
        self.rule(M + 12, 488, END - 12)
        limits = profiles["bounds"]

        def interval(v):
            return f"{v['extended_median_fold_low']:.3f}–{v['extended_median_fold_high']:.3f}"

        for i, label in enumerate(
            [
                "Without markers",
                "Relative to 4 epithelial markers",
                "Relative to 8 epithelial markers",
            ]
        ):
            row = limits["primary"][i]
            y = 508 + 24 * i
            self.text(M + 12, y, label, 9.7, "bold")
            self.text(
                312, y, f"{row['observed_median_fold']:.3f}×", 10, "reg", INK, "right"
            )
            self.text(432, y, interval(row), 10, "bold", RUST if i else TEAL, "right")
            self.text(END - 12, y, interval(limits["cpm"][i]), 10, "reg", INK, "right")
        self.para(
            594,
            "Ratios compare log-scale medians in lesions and six uterine controls. The first two columns of numbers use median-ratio normalization. The last repeats the range using counts per million. Ranges vary the four hypothetical profiles only. No extra RNA measurements were imputed.",
            634,
            size=10,
            step=14.2,
        )
        self.point(
            660,
            "Markers change what the tissue result can tell us",
            "GCLC stays low in mixed tissue. Relative to either epithelial panel the possible range includes 1. Cell mix and cell state can affect both the markers and GCLC. Neither analysis times the production or return of glutathione.",
            711,
            RUST,
        )
        self.links(
            728,
            [
                ("Study design", HOME + "PROFILES.md"),
                ("Expression ratios", HOME + "results/balance_means.tsv"),
                ("Marker checks", HOME + "results/label_bounds.tsv"),
                ("Sample labels", HOME + "results/sdrf_overlap.tsv"),
                ("Wider search", HOME + "ARCHIVES.md"),
            ],
        )
        self.page.showPage()

    def registration(self):
        self.begin("Trial registrations")
        d = self.data["registry"]
        self.heading(86, "Do registered studies track recovery?", 21.4)
        self.para(
            112,
            f"I checked archived descriptions from {d['coverage']:,} fertility registrations in five registries. The outcome fields describe what investigators planned to measure. I checked posted results separately where those fields were available in the ClinicalTrials.gov records.",
            153,
        )
        self.rect(M, 168, TW, 117, SOFTGRAY)
        for i, (n, subtitle, desc, shade) in enumerate(
            [
                (
                    d["named"],
                    "Named endometriosis",
                    "or related lesions in the title or condition",
                    TEAL,
                ),
                (
                    d["redox"],
                    "Listed oxidative measures",
                    "among the 66 named registrations",
                    TEAL,
                ),
                (
                    d["direct"],
                    "Listed GSH-related terms",
                    "including GCL or GPX in the 66 outcome descriptions",
                    RUST,
                ),
            ]
        ):
            x = M + 13 + i * 173
            if i:
                self.rule(x - 9, 181, x - 9, 271, LINE, 0.85)
            self.text(x, 210, str(n), 29, "serif", shade)
            self.text(x, 231, subtitle, 9.65, "bold")
            self.para(249, desc, 273, x, 151, size=9.55, step=13.3)
        self.para(
            308,
            f"Of the full records, {d['three_mentions']} mentioned both endometriosis and a glutathione-related term. All three listed endometriosis as an exclusion or required its absence. Two endometrioma registrations with broader oxidative measures may refer to the same study.",
            347,
            size=10.35,
            step=14.4,
        )
        self.heading(384, "Two leads in human ovarian cells", 18.8)
        self.point(
            413,
            "Granulosa cells · planned GCL expression",
            "A protocol for polycystic ovary syndrome mentions GCLC and GCLM gene expression. It cannot supply a healthy ovarian reference, a measurement of GCL activity or a recovery time.",
            461,
        )
        samples = d["cumulus"]
        total = int(sum(r["enrollment_in_group"] for r in samples))
        count = int(sum(r["samples_in_description"] for r in samples))
        self.point(
            483,
            "Cumulus cells · posted GPX3 expression",
            f"An IVF study enrolled {total} people. Its gene expression results refer to {count} samples from the cells surrounding eggs. Treating samples as independent people would exaggerate precision. GPX3 is a peroxidase. The RNA result cannot tell us how fast cells make glutathione.",
            533,
            RUST,
        )
        self.rule(M, 552, END)
        self.heading(584, "What could the search have missed?", 17.6)
        coverage = d["title_check"]
        self.para(
            609,
            f"A separate women’s health collection had {coverage['specific_title']} titles naming endometriosis or related lesions. Just {coverage['same_ID_and_title']} of these IDs also appeared in the fertility collection. Titles alone cannot rule out unlisted assays. Current registry records may also differ from these archived versions.",
            650,
            size=10.6,
            step=15,
        )
        self.rect(M, 671, TW, 37, MINT)
        self.text(
            M + 12,
            694,
            "A follow-up visit after treatment does not establish when glutathione recovered.",
            10.7,
            "bold",
            TEAL,
        )
        self.links(
            729,
            [
                ("Registry review", HOME + "REGISTRIES.md"),
                ("Study IDs", HOME + "results/registry_named.tsv"),
                ("Granulosa protocol", "https://en.irct.ir/trial/44573"),
                (
                    "Cumulus results",
                    "https://clinicaltrials.gov/study/NCT02606500?tab=results",
                ),
                ("Further timing checks", HOME + "results/registry_timing.tsv"),
            ],
        )
        self.page.showPage()

    def final(self):
        self.begin("Recovery model")
        self.heading(85, "Can a smaller pool refill just as quickly?")
        self.para(
            111,
            "Imagine two pools that have each lost 60% of their own starting amount. Supply is constant and loss is proportional to the amount left. Give one pool half the supply but the same turnover. Both close half their starting gap at the same time.",
            148,
            size=11.1,
            step=16.2,
            fill=INK,
        )
        self.text(
            M, 177, "ARTIFICIAL EXAMPLE    /    ARBITRARY UNITS", 9.15, "bold", RUST
        )
        for x, txt, c in [(326, "Reference", RUST), (431, "Half the supply", TEAL)]:
            if c == RUST:
                self.page.setDash([5, 3])
            self.rule(x, 174, x + 19, c=c, thick=2.2)
            self.page.setDash([])
            self.text(x + 24, 177, txt, 9.3, "bold", SOFT)
        for i, label in enumerate(
            ["Amount in the pool", "Fraction of starting gap closed"]
        ):
            x = M + i * 268
            self.rect(x, 191, 256, 196, SOFTGRAY)
            self.text(x + 13, 212, label, 10.65, "bold")

            def a(t, offset=x):
                return offset + 39 + 49 * t

            def b(p):
                return 342 - 106 * p

            for r in [0, 0.25, 0.5, 0.75, 1]:
                self.rule(a(0), b(r), a(4), c=LINE, thick=0.5)
                self.text(
                    a(0) - 6,
                    b(r) + 3,
                    f"{r:.0%}" if i else f"{r:g}",
                    8.1,
                    "reg",
                    SOFT,
                    "right",
                )
            for tick in range(5):
                self.text(a(tick), 358, str(tick), 8.2, "reg", SOFT, "center")
            self.text(a(2), 375, "Time after removal", 8.85, "bold", SOFT, "center")
            for k, c in [(1, TEAL), (0, RUST)]:
                z = self.data["clocks"][k]
                base = float(z["baseline"])
                turn = float(z["turnover"])
                line = self.page.beginPath()
                for j in range(201):
                    t = 4 * j / 200
                    v = (
                        1 - math.exp(-turn * t)
                        if i
                        else base * (1 - 0.6 * math.exp(-turn * t))
                    )
                    fn = line.moveTo if j == 0 else line.lineTo
                    fn(a(t), H - b(v))
                self.page.setDash([5, 3] if k == 0 else [])
                self.page.setStrokeColor(color(c))
                self.page.setLineWidth(1.9 if k == 0 else 2.9)
                self.page.drawPath(line, stroke=1, fill=0)
                self.page.setDash([])
                self.circle(
                    a(math.log(2) / turn),
                    b(0.5 if i else 0.7 * base),
                    3.1 if k == 0 else 4.5,
                    c,
                )
        self.para(
            408,
            "The points mark half-return. The curves on the right overlap. Changing turnover can make the lower-supply pool return more slowly or more quickly. No human recovery rates enter this model.",
            438,
            size=10.3,
            step=14.6,
        )
        self.heading(467, "What would resolve the question?", 18.4)
        self.point(
            496,
            "Compare the same recovery window across cells",
            "We need both lesion cell types, unaffected uterine cells and relevant healthy ovarian cells after a common exposure with a verified end. Include parallel controls and record hormonal state.",
            546,
        )
        self.point(
            561,
            "Measure new synthesis and replenishment separately",
            "Trace newly made molecules over time and measure reduced and oxidized glutathione, recycling, uptake and losses. Account for cell death so that changing cell numbers cannot mimic recovery.",
            609,
        )
        self.point(
            626,
            "Check what happens to tissue and fertility",
            "Cell loss alone cannot demonstrate durable clearance. Regrowth, scarring, tissue function, ovarian reserve and fertility each need independent follow-up.",
            674,
        )
        self.rect(M, 683, TW, 25, DARK)
        self.text(
            M + 12,
            700,
            "GCL remains a hypothesis. These findings establish no safe treatment or cure.",
            10.65,
            "bold",
            WHITE,
        )
        self.links(
            728,
            [
                ("Recovery equations", HOME + "METHODS.md#what-the-model-can-identify"),
                ("Model values", HOME + "results/artificial_clocks.tsv"),
                ("Missing comparisons", HOME + "results/estimability.tsv"),
                ("Evidence ledger", HOME + "results/evidence.tsv"),
            ],
        )
        self.page.showPage()

    def build(self):
        self.first()
        self.timed()
        self.lesion()
        self.detection()
        self.ovary()
        self.validation()
        self.profiles()
        self.registration()
        self.final()
        if self.checks:
            raise ValueError(self.checks)
        self.page.save()


if __name__ == "__main__":
    out = ROOT / "gcl-recovery.pdf"
    Report(out).build()
    print("Wrote", out.name, out.stat().st_size, "bytes")
