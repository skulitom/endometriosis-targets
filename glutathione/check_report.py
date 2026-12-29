"""Optional offline presentation QA using Playwright and a locally installed Chromium."""

import itertools
import math
import shutil
import sys
from pathlib import Path

from playwright.sync_api import sync_playwright

from .build_report import ROOT, make_data


def check(file, shots=None):
    data = make_data()
    if shots:
        shots.mkdir(exist_ok=True, parents=True)
    with sync_playwright() as pw:
        browser = pw.chromium.launch(
            executable_path=shutil.which("chromium"), args=["--no-sandbox"]
        )
        for w in (320, 390, 720, 768, 1100, 1440):
            page = browser.new_page(
                offline=True,
                viewport={"width": w, "height": 930},
                color_scheme="dark" if w == 1100 else "light",
            )
            problems = []
            page.on(
                "pageerror", lambda error, issues=problems: issues.append(str(error))
            )
            page.on("request", lambda r, issues=problems: issues.append(r.url))
            page.set_content(file.read_text(encoding="utf-8"))
            assert not problems, problems
            assert page.locator("#records article").count() == 26
            assert page.locator("#timechart polyline").count() == 2
            assert page.locator("#timegrid tbody tr").count() == 10
            assert page.locator("#study option").count() == len(data["sets"])
            assert page.locator("#stripes .ratio").all_text_contents() == [
                "Ratio1.264×",
                "Ratio0.687×",
            ]
            assert all(
                v.startswith(("https://", "#"))
                for v in page.locator("a").evaluate_all(
                    "x=>x.map(a=>a.getAttribute('href'))"
                )
            )
            if shots:
                page.screenshot(path=str(shots / f"screen{w}.png"), full_page=True)
            for i, group in enumerate(data["sets"]):
                page.select_option("#study", str(i))
                assert group["study"] in page.locator("#geo").inner_text()
                for method in ("main", "mod", "GCLC", "GSS"):
                    page.select_option("#definition", method)
                    values = page.locator(".ratio").all_text_contents()
                    assert len(values) == len(group["rows"])
                    for value, row in zip(values, group["rows"], strict=True):
                        if method in ("main", "mod"):
                            genes = ["GCLC", "GSS"] + (
                                ["GCLM"] if method == "mod" else []
                            )
                            score = sum(row[g] for g in genes) / len(genes)
                        else:
                            score = row[method]
                        target = 2 ** (row["GSR"] - score)
                        assert math.isclose(
                            float(value[5:-1]), target, rel_tol=0, abs_tol=0.000501
                        )
                    assert page.evaluate("document.documentElement.scrollWidth") <= w
            for scope, wt, pred in itertools.product(
                ("all", "non-blood"),
                ("lines", "lineages"),
                ("S+R", "B", "components", "context"),
            ):
                page.select_option("#features", pred)
                page.select_option("#weight", wt)
                page.select_option("#scope", scope)
                rows = page.locator("#prediction .fit").all()
                assert len(rows) == 3
                for row, k in zip(rows, ["GSH_signal", "DR", "DB"], strict=True):
                    z = [
                        r
                        for r in data["fit"]
                        if (r["scope"], r["weight"], r["features"], r["y"])
                        == (scope, wt, pred, k)
                    ]
                    assert len(z) == 2
                    for s, r in zip(
                        row.locator("b").all_text_contents(), z, strict=True
                    ):
                        target = float(r["one_minus_mse_ratio"]) * 100
                        assert (target > 0) == ("lower" in s)
                        assert (
                            abs(float(s.split("%")[0].lstrip("<")) - abs(target))
                            < 0.00501
                        )
            for letter, rate in zip("ABCD", ("3", "10", "3", "3"), strict=True):
                page.select_option("#case", letter)
                assert page.locator(".measure").nth(1).text_content() == rate
                assert "1 → 2" in page.locator(".obs .num").text_content()
            page.locator("details").evaluate_all(
                "nodes=>nodes.forEach(node=>node.open=true)"
            )
            assert page.evaluate("document.documentElement.scrollWidth") <= w
            assert not problems, problems
            print("Offline checks passed at", w, "pixels.", flush=True)
            page.close()
        browser.close()


if __name__ == "__main__":
    check(
        Path(sys.argv[1]) if len(sys.argv) > 1 else ROOT / "glutathione.html",
        Path(sys.argv[2]) if len(sys.argv) > 2 else None,
    )
