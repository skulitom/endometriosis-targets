"""Build the four-page, vector PDF with ReportLab, Noto Serif and Open Sans."""

import itertools
import os
import sys
from pathlib import Path

from reportlab.lib.colors import HexColor
from reportlab.lib.utils import simpleSplit
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen import canvas

from .build_report import GEO, HOME, PUB, ROOT, make_data, one, read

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
DOI = "https://doi.org/"


def color(v):
    return HexColor(v)


class Report:
    def __init__(self, dest):
        path = Path(os.environ.get("GSH_FONT_ROOT", "/usr/share/fonts/truetype"))
        for name, font in [
            ("reg", "open-sans/OpenSans-Regular.ttf"),
            ("bold", "open-sans/OpenSans-Bold.ttf"),
            ("serif", "noto/NotoSerif-Regular.ttf"),
        ]:
            pdfmetrics.registerFont(TTFont(name, str(path / font)))
        dest.parent.mkdir(parents=True, exist_ok=True)
        os.environ.setdefault("SOURCE_DATE_EPOCH", "1798502400")
        self.page = canvas.Canvas(
            str(dest), pagesize=(W, H), pageCompression=1, invariant=1
        )
        self.page.setCreator("Endometriosis research | Codex (OpenAI)")
        self.page.setTitle("Endometriosis | Glutathione production and recycling")
        self.page.setAuthor("Codex (OpenAI) | Exploratory research")
        self.page.setSubject(
            "What human expression and protein data can show about a possible shared vulnerability"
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
                url.replace("/tree/main/glutathione/", "/blob/main/glutathione/"),
                (x, H - y - 3, b, H - y + size + 2),
                relative=0,
                thickness=0,
            )
            self.rule(x, y + 2.7, b, c=TEAL, thick=0.45)
            x = b + 17

    def begin(self, label):
        self.num += 1
        self.text(M, 34, "ENDOMETRIOSIS     /     GLUTATHIONE", 8.65, "bold", TEAL)
        self.text(
            END, 34, "29 DEC 2026      /      " + label, 8.4, "bold", SOFT, "right"
        )
        self.rule(M, 47, END)
        self.rule(M, 748, END)
        self.text(
            M,
            766,
            "Codex (OpenAI)   /   Exploratory research   /   No independent human review",
            8.25,
            "reg",
            SOFT,
        )
        self.links(766, [("Public research", HOME)], 427, 8.3)
        self.text(END, 766, f"{self.num}   /   4", 8.4, "bold", TEAL, "right")

    def title(self, y, txt, size=23):
        self.text(M, y, txt, size, "serif")

    def sub(self, y, txt):
        self.text(M, y, txt, 15.4, "serif")

    def alert(self, y, h, title, body, warm=False, size=10.5):
        self.rect(M, y, TW, h, SAND if warm else MINT, 7)
        self.text(M + 14, y + 20, title, 11.1, "bold", RUST if warm else TEAL)
        self.para(
            y + 38,
            body,
            y + h - 9,
            x=M + 14,
            width=TW - 28,
            size=size,
            step=14.8,
            fill=INK,
        )

    def marker(self, x, y, col, square=False):
        if square:
            self.rect(x - 3.3, y - 3.3, 6.6, 6.6, col, 0)
        else:
            self.page.setFillColor(color(col))
            self.page.circle(x, H - y, 3.75, stroke=0, fill=1)

    def chart(self, y):
        # Shared scale in log space. Shapes distinguish the two series.
        self.marker(M + 5, y - 3, TEAL)
        self.text(M + 15, y, "Production RNA", 9.5, "bold", TEAL)
        self.marker(164, y - 3, BLUE, True)
        self.text(174, y, "Recycling RNA", 9.5, "bold", BLUE)
        self.text(END, y, "Recycling / production", 9.15, "bold", SOFT, "right")
        left, right = 168, 389
        mid = (left + right) / 2
        self.rule(M, y + 10, END)
        for i, r in enumerate(read("tissue_scores", study="GSE179640")):
            cy = y + 37 + i * 56
            self.text(M, cy - 2, ["Stroma", "Gland lining"][i], 11.3, "bold")
            self.text(M, cy + 13, r["n_paired"] + " donor pairs", 9.6, "reg", SOFT)
            for j, (lab, col) in enumerate([("S", TEAL), ("R", BLUE)]):
                y0 = cy + (-9 if j == 0 else 10)
                x0 = mid + float(r[lab]) * (right - left) / 2
                self.rect(left, y0 - 6, right - left, 12, SOFTGRAY, 2)
                self.rule(mid, y0 - 6, mid, y0 + 6, SOFT)
                self.rule(mid, y0, x0, c=col, thick=1.6)
                self.marker(x0, y0, col, j == 1)
                self.text(
                    451,
                    y0 + 3.6,
                    f"{float(r['ratio_' + lab]):.3f}×",
                    10.5,
                    "bold",
                    col,
                    "right",
                )
            self.text(
                END, cy + 4, f"{float(r['ratio_B']):.3f}×", 14, "bold", INK, "right"
            )
            self.rule(M, cy + 27, END)
        for x, txt in [(left, "0.5×"), (mid, "1×"), (right, "2×")]:
            self.text(x, y + 135, txt, 8.7, "reg", SOFT, "center")

    def first(self):
        self.begin("MAIN FINDING")
        self.title(81, "Do both types of lesion cells rely on", 24.5)
        self.title(111, "glutathione recycling?", 24.5)
        self.alert(
            130,
            82,
            "A shared vulnerability has not been demonstrated.",
            "One study found less of an enzyme that makes glutathione in both lesion cell types. The clearest paired RNA comparison gave opposite estimates for recycling. Neither study shows that a temporary treatment could clear lesions and spare healthy tissue.",
        )
        self.para(
            237,
            "Glutathione helps protect cell membranes from damage involved in ferroptosis, an iron-dependent form of cell death. Cells can make fresh glutathione or recycle its oxidized form. RNA measurements give clues about the enzymes involved. They cannot establish how fast either process runs.",
            283,
        )
        self.sub(315, "Peritoneal lesion vs the same person’s uterine lining")
        self.chart(342)
        self.para(
            497,
            "A fold change of 1 means no estimated difference. Production uses the geometric mean of GCLC and GSS RNA fold changes. Recycling uses GSR. The last column divides those two summaries. The axis uses a log scale.",
            534,
            size=10.0,
            step=14.3,
        )
        self.text(M, 562, "Why the two results matter", 11.5, "bold")
        self.para(
            582,
            "Lesions contain supporting stromal cells and gland-lining epithelial cells. The ratio rose in the stromal estimate and fell in the gland estimate. Changing how much weight each production gene received, even including GCLM, never made the directions agree.",
            617,
        )
        self.para(
            645,
            "Seven people contributed to both analyses. Both uncertainty ranges include no change. We cannot tell how many individuals had the same response in both cell types. All participants in this comparison had endometriosis.",
            687,
        )
        self.links(
            718,
            [
                ("Tan et al. / GSE179640", GEO + "GSE179640"),
                ("Source contrasts", HOME + "/results/tissue_scores.tsv"),
                ("Uncertainty ranges", HOME + "/results/tissue_uncertainty.tsv"),
            ],
        )
        self.page.showPage()

    def timecourse(self, y):
        data = self.data["time"]
        left, right = M + 29, END - 14

        def xx(r):
            return left + (right - left) * r["hours"] / 96

        def yy(v):
            return y + 55 - v * 82

        for n in [-0.5, 0, 0.5]:
            pos = yy(n)
            self.text(
                M + 19, pos + 3, f"{n:+.1f}" if n else "0", 8.5, "reg", SOFT, "right"
            )
            self.rule(left, pos, right, c=SOFT if n == 0 else LINE)
        for h in [0, 12, 24, 36, 48, 72, 96]:
            self.text(xx({"hours": h}), y + 115, str(h), 8.6, "reg", SOFT, "center")
        for k, c, sq in [("S", TEAL, False), ("R", BLUE, True)]:
            for a, b in itertools.pairwise(data):
                self.rule(xx(a), yy(a[k]), xx(b), yy(b[k]), c, 1.5)
            for point in data:
                self.marker(xx(point), yy(point[k]), c, sq)
        self.marker(M + 5, y + 133, TEAL)
        self.text(M + 15, y + 136, "Production", 9.5, "bold", TEAL)
        self.marker(M + 103, y + 133, BLUE, True)
        self.text(M + 114, y + 136, "Recycling", 9.5, "bold", BLUE)
        self.text(
            END, y + 136, "Hours since differentiation began", 9, "reg", SOFT, "right"
        )

    def second(self):
        self.begin("COMPARISON GROUPS")
        self.title(82, "What else can change the ratio?")
        self.para(
            109,
            "A large recycling-to-production RNA ratio can result from more recycling RNA, less production RNA or both. The same direction can appear in tissue without a lesion.",
            143,
        )
        self.rect(M, 154, TW, 27, INK, 4)
        for x, lab in [
            (M + 10, "Within-study comparison"),
            (367, "Production"),
            (463, "Recycling"),
            (END - 10, "Ratio"),
        ]:
            self.text(
                x, 172, lab, 9.45, "bold", WHITE, "left" if x == M + 10 else "right"
            )
        rows = [
            (
                "Ovarian lesion cultures",
                "4 stromal cultures vs 5 uterine controls",
                one("culture_scales", scale="median_ratios_plus_one"),
            ),
            (
                "Second peritoneal cohort",
                "12 stromal vs 9 uterine profiles, 4 paired",
                one("tissue_scores", study="GSE213216"),
            ),
            (
                "Uterine controls by phase",
                "10 secretory vs 17 proliferative biopsies",
                one("reference_sensitivity", method="primary"),
            ),
            (
                "Ovarian support cells",
                "5 endometriosis vs 5 tubal infertility",
                one("granulosa_scales", method="median ratios"),
            ),
        ]
        for i, (title, sub, r) in enumerate(rows):
            y = 181 + i * 41
            if not i % 2:
                self.rect(M, y, TW, 41, SOFTGRAY, 0)
            self.text(M + 10, y + 16, title, 10.2, "bold")
            self.text(M + 10, y + 30, sub, 8.95, "reg", SOFT)
            for x, k, co in [
                (367, "ratio_S", TEAL),
                (463, "ratio_R", BLUE),
                (END - 10, "ratio_B", INK),
            ]:
                self.text(x, y + 25, f"{float(r[k]):.3f}×", 10.9, "bold", co, "right")
        self.para(
            363,
            "Each row has its own reference. Avoid comparing sizes across platforms. The second cohort’s uterine group includes seven profiles labeled with endometriosis and two without it. The support cells are granulosa cells, with no fully healthy comparator.",
            397,
            size=9.8,
            step=14.0,
        )
        self.sub(424, "Uterine cells change during preparation for pregnancy")
        self.text(
            M,
            443,
            "Mean log2 change in RNA from baseline in four laboratory series",
            9.55,
            "reg",
            SOFT,
        )
        self.timecourse(451)
        self.para(
            611,
            "Production RNA fell and recycling RNA rose by hour 96 in all four series. The cells were undergoing decidualization. The records describe no withdrawal of a ferroptosis treatment.",
            647,
        )
        self.para(
            666,
            "In the separate biopsy study above, the phase association remained after excluding seven reused profiles. Lower production RNA explained most of the shift.",
            693,
            size=10.35,
            step=14.9,
        )
        self.links(
            721,
            [
                ("Cultures", GEO + "GSE87809"),
                ("Second cohort", GEO + "GSE213216"),
                ("Cycle phase", GEO + "GSE51981"),
                ("Granulosa", GEO + "GSE192636"),
                ("Time course", "https://github.com/PavleV/DecidualisationTimecourse"),
            ],
        )
        self.page.showPage()

    def third(self):
        self.begin("MODEL CHECKS")
        self.title(82, "Can RNA predict reliance on recycling?", 22.3)
        self.para(
            109,
            "We tested the prediction method in human cancer cell lines with existing measurements. Each tissue lineage was kept out of training in turn. These cells cannot establish a treatment effect in reproductive tissue.",
            146,
        )
        self.sub(176, "Prediction from separate production and recycling RNA")
        self.rect(M, 193, TW, 26, INK, 4)
        for x, t in [
            (M + 9, "Measured endpoint"),
            (304, "Lines"),
            (430, "Linear model"),
            (END - 9, "Tree ensemble"),
        ]:
            self.text(x, 210, t, 9.35, "bold", WHITE, "left" if x == M + 9 else "right")
        for i, (k, label) in enumerate(
            [
                ("GSH_signal", "Reduced glutathione signal"),
                ("DR", "Cost of losing recycling"),
                ("DB", "Relative cost of recycling loss"),
            ]
        ):
            y = 219 + 35 * i
            if i % 2 == 0:
                self.rect(M, y, TW, 35, SOFTGRAY, 0)
            terms = {
                "panel": "RNA",
                "features": "S+R",
                "scope": "all",
                "weight": "lineages",
                "y": k,
            }
            self.text(M + 9, y + 22, label, 9.9, "bold")
            for model, x in [("linear", 430), ("trees", END - 9)]:
                r = one("nonlinear_check", algorithm=model, **terms)
                score = float(r["one_minus_mse_ratio"]) * 100
                if model == "linear":
                    self.text(
                        304, y + 22, f"{int(r['n_lines']):,}", 9.9, "reg", SOFT, "right"
                    )
                self.text(
                    x,
                    y + 22,
                    f"{abs(score):.2f}% " + ("lower" if score > 0 else "higher"),
                    10.1,
                    "bold",
                    TEAL if score > 10 else INK,
                    "right",
                )
        self.para(
            344,
            "Entries show how mean squared error changed relative to predicting the training average. Lower is better. Each held-out tissue lineage has the same weight. The smaller metabolite subset contained 24 lineages. The fitness panel contained 29.",
            381,
            size=9.95,
            step=14.1,
        )
        self.para(
            407,
            "Fitness cost measures impaired cell growth after loss of a gene. Relative cost compares GSR with the average of separate results for GCLC and GSS. None of these outcomes establishes ferroptotic death.",
            444,
        )
        self.alert(
            469,
            86,
            "RNA tracked protein levels better than it predicted dependence.",
            "In 308 cell lines with matched proteins, the RNA and protein contrasts tracked each other (rank correlation 0.752). The protein contrast tracked relative fitness cost poorly (0.045).",
            size=10.3,
        )
        self.sub(588, "Why glutathione levels alone cannot settle this")
        self.para(
            610,
            "Oxidation consumes two reduced molecules. Recycling restores them. If both reactions speed up by equal amounts, the measured glutathione levels can follow identical paths. Even repeated measurements could miss that change.",
            647,
        )
        self.para(
            670,
            "The chemical model keeps those rates separate. Its worked examples are mathematical illustrations. No rate was fitted to a person or lesion.",
            702,
        )
        self.links(
            724,
            [
                ("DepMap", "https://depmap.org/portal/"),
                ("Ferro-Arch", "https://github.com/Li-Hongmin/ferro-arch"),
                ("CCLE metabolomics", DOI + "10.1038/s41591-019-0404-8"),
                ("Protein panel", DOI + "10.1016/j.cell.2019.12.023"),
                ("Equations", HOME + "/balance.py"),
            ],
        )
        self.page.showPage()

    def fourth(self):
        self.begin("RESEARCH DECISION")
        self.title(81, "What would make the lead convincing?")
        self.para(
            108,
            "The most useful observation comes from a human study that examined the two lesion populations separately. The open question is whether the enzyme difference changes what the cells need to survive.",
            145,
        )
        self.sub(179, "1   Establish what changes in both cell types")
        self.para(
            203,
            "Marcellin and colleagues reported lower levels of glutamate-cysteine ligase (GCL) and NRF2 in both purified lesion compartments than in control endometrium. GCL performs the first step of production. The abstract does not resolve its subunits, activity or dependence on recycling.",
            256,
        )
        self.para(
            271,
            "A separate mouse result linked NRF2 loss with larger, more fibrotic implants. A weaker antioxidant marker cannot be assumed to mean that a lesion will disappear.",
            302,
        )
        self.links(
            319,
            [
                (
                    "Marcellin et al. / human cells and mice",
                    DOI + "10.1016/j.freeradbiomed.2017.04.362",
                ),
                ("Other human GSH evidence", PUB + "31439975/"),
            ],
        )
        self.rule(M, 337, END)
        self.sub(365, "2   Distinguish temporary stress from lasting clearance")
        self.para(
            389,
            "Li and colleagues found greater sensitivity during exposure in human lesion stromal cultures. The lesion regression observation came from mice. Gland cell survival, recovery after withdrawal and the ability of survivors to restart growth remain open.",
            435,
        )
        self.para(
            449,
            "The decisive comparison would link independently measured production and recycling with irreversible loss in both populations. New lesions and regrowth at the original site require separate follow-up.",
            486,
        )
        self.links(
            508,
            [
                ("Li et al. / stromal response", DOI + "10.1093/humrep/deaa363"),
                ("Liang et al. / resistance", DOI + "10.1002/advs.202408220"),
                ("Prior reports", HOME + "/EARLIER.md"),
            ],
        )
        self.rule(M, 527, END)
        self.sub(555, "3   Protect uterine and ovarian function")
        self.para(
            579,
            "GCLC, GSS and GSR protein values were recorded together in 25 of 26 immature and 28 of 28 mature eggs in the authors’ analysis sets. These counts refer to eggs. They do not establish toxicity or safety. Uterine preparation, ovarian reserve, egg quality, pregnancy and live birth need their own evidence.",
            629,
        )
        self.links(
            649,
            [
                (
                    "Slavov Lab / human eggs",
                    "https://github.com/SlavovLab/single_cell_oocyte",
                ),
                ("Egg coverage", HOME + "/results/egg_coverage.tsv"),
                ("Study sources and limitations", HOME + "/SOURCES.md"),
            ],
        )
        self.alert(
            667,
            67,
            "These findings do not establish a treatment or cure.",
            "This exploratory search relied on accessible public snapshots. Direct archive access was limited. Unavailable or newer evidence could change the assessment.",
            warm=True,
            size=10.05,
        )
        self.page.showPage()

    def write(self):
        self.first()
        self.second()
        self.third()
        self.fourth()
        if self.checks:
            raise ValueError(f"Review text placement {self.checks}")
        self.page.save()


if __name__ == "__main__":
    Report(Path(sys.argv[1]) if len(sys.argv) > 1 else ROOT / "glutathione.pdf").write()
