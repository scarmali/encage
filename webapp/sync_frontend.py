#!/usr/bin/env python3
"""Regenerate templates/ and static/ from frontend/.

frontend/ is the single source of truth for the UI. The Flask single-service
deployment (Option A in the README) needs the same pages with Jinja url_for()
calls instead of relative paths, plus the assets under static/. Keeping them in
sync by hand is how they drift, so this script does it mechanically:

    python3 sync_frontend.py

Run it after any edit to frontend/*.html, *.css or *.js, and commit the result.
"""

import re
import shutil
from pathlib import Path

HERE = Path(__file__).resolve().parent
FRONTEND = HERE / "frontend"
TEMPLATES = HERE / "templates"
STATIC = HERE / "static"

# Assets referenced from the HTML that Flask serves out of static/.
ASSETS = [
    "favicon.png",
    "apple-touch-icon.png",
    "style.css",
    "logo.png",
    "script.js",
    "about.js",
    "report-preview.png",
    "hero-cage.png",
    "evidence-icon.png",
    "icon-open-web.png",
    "icon-charge-informed.png",
    "icon-descriptor-guided.png",
    "icon-structure-aware.png",
]

# Files copied verbatim into static/. config.js is deliberately excluded: it only
# exists for the split deployment, where the frontend has to be told the API's
# origin. Served by Flask, the API is same-origin and no config is needed.
VERBATIM = ["style.css", "script.js", "about.js"]


def to_template(html: str) -> str:
    for asset in ASSETS:
        html = html.replace(
            f'"{asset}"', "\"{{ url_for('static', filename='" + asset + "') }}\""
        )
    html = html.replace('"about.html"', "\"{{ url_for('about') }}\"")
    html = html.replace('"about.html#', "\"{{ url_for('about') }}#")
    html = html.replace('"index.html"', "\"{{ url_for('index') }}\"")
    html = html.replace('"index.html?', "\"{{ url_for('index') }}?")
    # config.js is frontend-only (see VERBATIM above).
    html = re.sub(r'^.*<script src="config\.js"></script>\n', "", html, flags=re.M)
    return html


def main() -> None:
    TEMPLATES.mkdir(exist_ok=True)
    STATIC.mkdir(exist_ok=True)

    for page in ("index.html", "about.html"):
        (TEMPLATES / page).write_text(to_template((FRONTEND / page).read_text()))
        print(f"templates/{page}")

    for name in VERBATIM:
        shutil.copy2(FRONTEND / name, STATIC / name)
        print(f"static/{name}")


if __name__ == "__main__":
    main()
