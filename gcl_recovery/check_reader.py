"""Exercise the offline reader in a local Chromium. Run with python -m gcl_recovery.check_reader."""

import math
import shutil
import sys
from pathlib import Path

from playwright.sync_api import sync_playwright

from .reports import ROOT, make_data

CHECK = """
()=> {
  const fail = [];
  const w = document.documentElement.clientWidth;
  if(document.documentElement.scrollWidth>w)
    fail.push('page scrolls horizontally');
  for(const svg of document.querySelectorAll('.chart svg')){
    const {width,height}=svg.viewBox.baseVal;
    const boxes=[];
    for (const e of svg.querySelectorAll('text,rect,circle,line,polyline')){
      const b=e.getBBox();
      if(b.x< -1 || b.x+b.width>width+1 || b.y< -1 || b.y+b.height>height+1)
        fail.push([svg.parentElement.id,e.tagName,e.textContent,b.x,b.y,b.width,b.height]);
      if(e.tagName!=='text') continue;
      for(const [prior,p] of boxes){
        if(b.x < p.x+p.width && p.x < b.x+b.width &&
             b.y < p.y+p.height-1 && p.y < b.y+b.height-1)
          fail.push([svg.parentElement.id,e.textContent,prior]);
      }
      boxes.push([e.textContent,b]);
    }
  }
  for(const table of document.querySelectorAll('table')){
    if(table.clientWidth>table.parentNode.clientWidth+1)
      fail.push([table.id,table.clientWidth,table.parentNode.clientWidth]);
  }
  return fail;
}
"""


def fold(x):
    return "Unavailable" if x is None else f"{x:.3f}×"


def check(p, width, d, shots):
    def text(s):
        return p.locator("#" + s).text_content()

    def set_value(identifier, value):
        p.locator("#" + identifier).evaluate(
            """(e,v)=>{e.value=v;e.dispatchEvent(new Event('input',{bubbles:true}));}""",
            str(value),
        )

    def bounds(where):
        failed = p.evaluate(CHECK)
        assert not failed, (width, where, failed)

    def click(s):
        p.locator("#" + s).click()

    if shots:
        p.screenshot(path=str(shots / f"home-{width}.png"))
    assert p.locator(".chart svg").count() == 9
    assert p.locator("#study option").count() == len(d["studies"])
    assert p.locator("#entries article").count() == 6
    p.locator("details").evaluate_all("d=>d.forEach(e=>e.open=true)")
    for key, button in [
        ("stage", "prior"),
        ("early", "earlier"),
        ("parallel", "parallel"),
    ]:
        click(button)
        assert p.locator("#" + button).get_attribute("aria-pressed") == "true"
        assert p.locator("#time-table tbody tr").all_text_contents() == [
            k + "".join(map(fold, z[key])) for k, z in d["organoid"].items()
        ]
        for g, r in d["organoid"].items():
            p.select_option("#timed-gene", g)
            assert text("timed-facts").startswith(g)
            assert fold(r[key][2]) in text("timed-facts")
            svg = p.locator("#stage-plot svg")
            assert svg.locator("rect").count() == (2 if key == "parallel" else 3)
            assert ", ".join(map(fold, r[key])) in svg.get_attribute("aria-label")
            if key == "parallel":
                assert "No data" in text("stage-plot") and fold(r["change"]) in text(
                    "timed-facts"
                )
            bounds((g, key))
    for state, values in d["states"].items():
        p.select_option("#state", state)
        assert p.locator("#state-plot circle").count() == 6
        assert p.locator("#state-table tbody tr").count() == 6
        for i, v in enumerate(values):
            cells = (
                p.locator("#state-table tbody tr")
                .nth(i)
                .locator("td")
                .all_text_contents()
            )
            assert abs(float(cells[0][:-1]) - v["approx_pooled_percent"]) < 0.051
            lo, hi = map(float, cells[1][:-1].split("–"))
            assert (
                lo == v["approx_min_of_three_percent"]
                and hi == v["approx_max_of_three_percent"]
            )
        bounds(state)
    p.select_option("#state", "ciliated")
    for btn, kind in [
        ("pair", "pair_weighted_fraction"),
        ("lineage", "equal_lineage_fraction"),
    ]:
        click(btn)
        assert p.locator("#" + btn).get_attribute("aria-pressed") == "true"
        expected = [f"{100 * r[kind]:.1f}%" for r in d["pool"]["rows"]]
        assert (
            p.locator("#pool-table tbody tr td:last-child").all_text_contents()
            == expected
        )
        assert expected[0] in text("pool-facts")
        assert f"{100 * d['pool']['model'][kind]:.1f}%" in text("pool-facts")
        bounds(btn)
    for key, v in d["studies"].items():
        p.select_option("#study", key)
        assert text("study-desc") == v["description"]
        assert text("study-note") == v["note"]
        assert p.locator("#study-link").get_attribute("href") == v["link"]
        assert p.locator("#forest svg circle").count() == len(v["rows"])
        expected = []
        for a in v["rows"]:
            row = a["label"] + a["n"]
            for i, g in enumerate(("GCLC", "GCLM")):
                row += fold(a[g])
                if a["bands"]:
                    row += "–".join(f"{x:.2f}" for x in a["bands"][i])
            expected.append(row)
        assert p.locator("#tissue-table tbody tr").all_text_contents() == expected
        bounds(key)
    for site, genes in d["mixing"].items():
        p.select_option("#site", site)
        for gene, entry in genes.items():
            p.select_option("#mix-gene", gene)
            assert text("as-is") == fold(entry["observed_ratio"])
            for share, cls in [(0, "Stromal"), (100, "Epithelial")]:
                set_value("ep-share", share)
                r = entry[cls]
                assert text("as-if") == fold(r["test_value"] / r["reference_value"])
            for button, group in [("mix-reset", "reference"), ("mix-test", "test")]:
                click(button)
                rounded = float(text("as-if")[:-1])
                assert (
                    abs(rounded - entry["fixed_" + group + "_weights_ratio"]) < 0.00055
                )
    for site, refs in d["donors"]["sites"].items():
        p.select_option("#signal-site", site)
        for ref, genes in refs.items():
            p.select_option("#signal-ref", ref)
            for gene, series in genes.items():
                p.select_option("#signal-gene", gene)
                assert text("signal-caption").startswith(gene + " ")
                assert text("signal-caption").endswith(d["donors"]["refs"][ref].lower())
                assert ("Only 30" in text("signal-limit")) == (site == "EcO")
                expected = []
                for key in ["detection_ratio", "per_detection_ratio", "mean_ratio"]:
                    expected.extend(
                        fold(series[t][key]) for t in ["Stromal", "Epithelial"]
                    )
                assert (
                    p.locator("#signal-table tbody td").all_text_contents() == expected
                )
                for group in series.values():
                    for key in ["test_count", "reference_count"]:
                        hits, n = group[key]
                        assert f"{hits:,} of {n:,}" in text("signal-counts")
                assert p.locator("#signal-plot circle").count() == 3
                bounds((site, ref, gene))
    p.select_option("#signal-site", "EcP")
    p.select_option("#signal-ref", "Ctrl")
    p.select_option("#signal-gene", "GCLC")
    for pool, vals in d["profiles"]["comparisons"].items():
        p.select_option("#balance-ref", pool)
        for key, k in [
            ("two-genes", "relative_two"),
            ("three-genes", "relative_three"),
        ]:
            click(key)
            for cell, data in vals["values"].items():
                assert cell + fold(data[k]) in text("balance-table")
                if pool == "paired":
                    lo, hi = data["uncertainty"][k]
                    assert f"{lo:.3f}–{hi:.3f}" in text("balance-table")
                else:
                    assert "Unavailable" in text("balance-table")
            assert p.locator("#balance-plot circle").count() == 2
            bounds((pool, key))
    p.select_option("#balance-ref", "paired")
    click("two-genes")
    for model, items in d["profiles"]["bounds"].items():
        p.select_option("#bounds-scale", model)
        for v in items:
            lo = v["extended_median_fold_low"]
            hi = v["extended_median_fold_high"]
            assert v["name"] + fold(
                v["observed_median_fold"]
            ) + f"{lo:.3f}–{hi:.3f}" in text("bounds-table")
        assert p.locator("#bounds-plot circle").count() == 3
        bounds(model)
    p.select_option("#bounds-scale", "primary")
    for row, source in zip(
        p.locator("#fluid-table tbody tr").all_text_contents(), d["fluid"], strict=True
    ):
        assert row.endswith(
            fold(source["geometric_ratio"])
            + f"{source['welch_low']:.2f}–{source['welch_high']:.2f}"
        )
    for v, k in [(0.5, 1), (1.5, 0.25), (0.25, 2), (1.25, 0.65), (0.65, 1.6)]:
        set_value("supply", v)
        set_value("turnover", k)
        cells = p.locator(
            "#simulation-table tbody tr td:last-child"
        ).all_text_contents()
        target = [
            v / k,
            0.4 * v / k,
            0.6 * v,
            math.log(2) / k,
            v / k * (1 - 0.6 * math.exp(-k)),
        ]
        assert all(
            abs(float(s) - n) < 0.000501
            for s, n in zip(cells[:-1], target, strict=True)
        )
        assert cells[-1] == f"{1 - math.exp(-k):.1%}"
        for flag in ["amount", "fraction"]:
            click(flag)
            assert p.locator("#simulation circle").count() == (
                2 if flag == "fraction" else 0
            )
            bounds((v, k, flag))
    click("restore")
    assert text("rate") == "0.50" and text("loss") == "1.00"
    p.select_option("#record-set", "archives")
    assert text("count") == "6 of 358 matching records"
    click("more")
    assert text("count") == "16 of 358 matching records"
    for identifier in [
        "12860343",
        "31439975",
        "33378529",
        "GSE247695",
        "10.1016/j.yexcr.2023.113851",
    ]:
        p.fill("#search", identifier)
        assert identifier in text("entries")
        # The related study mentions 31439975 in its overlap caveat.
        matches = [identifier, "33678318"] if identifier == "31439975" else [identifier]
        assert p.locator("#entries article a").all_text_contents() == matches
        bounds(identifier)
    click("registry-open")
    assert text("count") == "6 of 47 matching records"
    assert p.input_value("#record-set") == "registry" and p.input_value("#search") == ""
    if shots:
        p.locator("#reg-head").screenshot(path=str(shots / f"registry-{width}.png"))
    bounds("registry")
    while p.locator("#more").is_visible():
        click("more")
    assert p.locator("#entries article a").all_text_contents() == [
        r["id"] for r in d["registry"]["leads"]
    ]
    for terms, item in [
        ("granulosa gclm", "IRCT20191226045899N1"),
        ("gpx3 cumulus", "NCT02606500"),
        ("imaging", "NCT04481321"),
        ("NCT05460858", "NCT05460858"),
    ]:
        p.fill("#search", terms)
        assert item in p.locator("#entries article a").all_text_contents()
        bounds(item)
    p.select_option("#record-set", "evidence")
    p.fill("#search", "mtbls8621")
    assert "MTBLS8621" in text("entries")
    p.fill("#search", "no-such-record")
    assert p.locator("#entries article").count() == 0
    click("clear")
    while p.locator("#more").is_visible():
        click("more")
    assert p.locator("#entries article a").all_text_contents() == [
        r["id"] for r in d["evidence"]
    ]
    assert all(
        v.startswith(("https://", "#"))
        for v in p.locator("a").evaluate_all("els=>els.map(a=>a.getAttribute('href'))")
    )
    bounds("records")
    if shots:
        for part in [
            "uterus",
            "states",
            "lesions",
            "composition",
            "donors",
            "profiles",
            "tissue-check",
            "ovary",
            "pool",
            "model",
        ]:
            p.locator("#" + part).screenshot(path=str(shots / f"{part}-{width}.png"))


def main(shots=None):
    if shots:
        shots.mkdir(exist_ok=True, parents=True)
    data = make_data()
    document = (ROOT / "gcl-recovery.html").read_text(encoding="utf-8")
    with sync_playwright() as pw:
        browser = pw.chromium.launch(executable_path=shutil.which("chromium"))
        for width in [320, 390, 720, 805, 940, 1100, 1440]:
            issues = []
            page = browser.new_page(
                offline=True, viewport={"width": width, "height": 930}
            )
            page.on("pageerror", lambda e, errors=issues: errors.append(str(e)))
            page.on("request", lambda req, errors=issues: errors.append(req.url))
            page.on(
                "console",
                lambda msg, errors=issues: (
                    errors.append(msg.text) if msg.type == "error" else None
                ),
            )
            page.set_content(document)
            check(page, width, data, shots)
            assert not issues, issues
            page.close()
            print(width, "px passed")
        browser.close()


if __name__ == "__main__":
    main(Path(sys.argv[1]) if len(sys.argv) > 1 else None)
