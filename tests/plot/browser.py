"""Optional Chromium check for interactions and subpixel pulses. See docs/plot.md."""
import argparse
import math
from pathlib import Path
import struct
import subprocess
import tempfile


def generate(source):
    # More than a thousand samples per pixel. Both extrema fall within
    # the same pixel, and the two events are only one binary64 step apart.
    size, index = 1_000_000, 412_357
    with source.open("wb") as out:
        out.write(b"Title: Mirch transient\nDate: test\nPlotname: Transient Analysis\nFlags: real\n"
                  b"No. Variables: 2\nNo. Points: 1000000\nVariables:\n\t0\ttime\ttime\n"
                  b"\t1\tv(out)\tvoltage\nBinary:\n")
        pack = struct.Struct("=dd").pack
        start = index * 1e-9
        for i in range(size):
            if i == index:
                out.write(pack(start, 1))
            elif i == index+1:
                out.write(pack(math.nextafter(start, math.inf), -1))
            else:
                out.write(pack(i*1e-9, 0))
    return start


def check(page, html, start):
    errors = []
    page.on("pageerror", lambda exc: errors.append(str(exc)))
    page.goto(html.as_uri())
    assert page.locator("h1").text_content() == "</script><b>Title</b>"
    assert not page.locator("b").count()
    assert page.locator("canvas").count() == 1
    # Read actual raster contents. A straight line through zero or a
    # one-sided escape cannot hit both the top and bottom quarters.
    bands = page.locator("canvas").evaluate("""c => {
        const ctx = c.getContext('2d');
        const {data} = ctx.getImageData(0,0,c.width,c.height);
        const found = new Set();
        for (let i=0;i<data.length;i+=4) {
            // Exclude axis labels and neutral grid lines.
            if (i/4 % c.width < c.width/4 || data[i+3] < 100) continue;
            if (data[i+1]-data[i]>55) found.add(Math.floor(i/4/c.width*4/c.height));
        }
        return [...found]
    }""")
    assert set(bands) == set(range(4)), bands
    def button(name):
        return page.get_by_role("button", name=name, exact=True)

    button("Max").click()
    button("Min").click()
    a, b = (page.locator("#"+key) for key in "ab")
    assert float(a.get_attribute("title").split()[2]) == start
    assert float(b.get_attribute("title").split()[2]) == math.nextafter(start, math.inf)
    diff = page.locator("#delta").text_content()
    assert diff.startswith("Δ ") and float(diff.split()[1]) > 0, diff
    page.keyboard.press("]")
    assert float(a.get_attribute("title").split()[2]) == math.nextafter(start, math.inf)
    page.keyboard.press("Escape")
    assert a.text_content().strip().endswith("—")
    button("Hide all").click()
    assert page.locator("canvas").is_hidden()
    button("Show all").click()
    button("Light").click()
    box = page.locator("canvas").bounding_box()
    y = box["y"] + box["height"] / 2
    before = page.locator("#hover").text_content()
    page.mouse.move(box["x"] + .25*box["width"], y)
    page.mouse.down()
    page.mouse.move(box["x"] + .6*box["width"], y)
    page.mouse.up()
    page.mouse.move(0, 0)
    assert page.locator("#hover").text_content() != before
    button("Fit").click()
    assert page.locator("#hover").text_content() == before
    page.set_viewport_size({"width": 390, "height": 820})
    button("Max").click()
    button("Min").click()
    assert page.evaluate("document.documentElement.scrollWidth") == 390
    assert not errors, errors


def check_eye(page, mirch, folder):
    # The unsampled middle .6 UI would look like a slow ramp if joined.
    # Every transition that WAS sampled within the window is near a UI edge.
    data = folder/"sparse.csv"
    html = folder/"eye.html"
    with data.open("w") as out:
        print("time,v(rx)", file=out)
        for i in range(301):
            if not 20 < i % 100 < 80:
                print(f"{i/100},{int(i%100 > 50)}", file=out)
    subprocess.run([mirch, "plot", data, "--eye", "1s", "-o", html], check=True, capture_output=True)
    page.set_viewport_size({"width": 1280, "height": 800})
    page.goto(html.as_uri())
    assert "2 windows" in page.locator("#info").text_content()
    assert "0.60 UI" in page.locator("#info").text_content()
    assert page.locator("#notes").is_visible()
    counts = page.locator("canvas").evaluate("""c => {
        const ctx = c.getContext('2d');
        const {data} = ctx.getImageData(0,0,c.width,c.height);
        let gap=0, edge=0;
        for(let i=0;i<data.length;i+=4){
            if(data[i+3]<70 || data[i+1]-data[i]<55)continue;
            const x=(i/4%c.width)/c.width;
            if(x>.26&&x<.34)gap++;
            if(x>.5&&x<.58)edge++;
        }
        return [gap,edge];
    }""")
    assert counts[0] == 0 and counts[1] > 50, counts
    page.get_by_role("button", name="Eye", exact=True).click()
    assert page.locator("#info").text_content() == ""
    assert "3 s" in page.locator("#hover").text_content()
    page.get_by_role("button", name="Eye", exact=True).click()
    assert "2 s" in page.locator("#hover").text_content()


def check_offsets(page, mirch, folder):
    # Both absolute endpoints would otherwise get the same label at every tick.
    source, html = folder/"offset.csv", folder/"offset.html"
    source.write_text("time,v(high)\n1,1000\n1.0000000000000002,1000.000000000001\n")
    subprocess.run([mirch, "plot", source, "-o", html], check=True, capture_output=True)
    page.goto(html.as_uri())
    heading = page.locator("section .head").text_content()
    assert "relative to 1000 V" in heading and "relative to 1 s" in heading, heading
    assert "1000.000000000001" in page.locator("#signals").text_content()


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("mirch", type=Path)
    cli.add_argument("--chromium", help="optional local Chromium executable")
    args = cli.parse_args()
    from playwright.sync_api import sync_playwright

    with tempfile.TemporaryDirectory(prefix="mirch plot browser ") as folder:
        source = Path(folder) / "pulse.raw"
        html = source.with_suffix(".html")
        start = generate(source)
        subprocess.run([args.mirch.resolve(), "plot", source, "-o", html,
                        "--title", "</script><b>Title</b>"], check=True, capture_output=True)
        with sync_playwright() as driver:
            browser = driver.chromium.launch(executable_path=args.chromium)
            try:
                page = browser.new_page(viewport={"width": 1280, "height": 800},
                                        color_scheme="dark", offline=True)
                check(page, html, start)
                check_eye(page, args.mirch.resolve(), Path(folder))
                check_offsets(page, args.mirch.resolve(), Path(folder))
            finally:
                browser.close()


if __name__ == "__main__":
    main()
