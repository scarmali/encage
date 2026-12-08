#!/usr/bin/env python3
"""Regenerate templates/ and static/ from frontend/.

frontend/ is the single source of truth for the UI. The Flask single-service
deployment (Option A in the README) needs the same pages with Jinja url_for()
calls instead of relative paths, plus the assets under static/. Keeping them in
sync by hand is how they drift, so this script does it mechanically:

    python3 sync_frontend.py

Run it after any edit to frontend/*.html, *.css or *.js, and commit the result.

It also stamps each asset reference with a short hash of that file's contents
(style.css?v=a1b2c3d4). style.css is served with "max-age=14400", so without a
stamp a returning visitor keeps their cached copy for up to four hours after a
deploy and sees new HTML against an old stylesheet. Changing the URL whenever
the bytes change makes a deploy take effect immediately, and leaves the URL
alone when they do not, so unchanged assets stay cached. The stamps are written
back into frontend/*.html, so that is still the file that gets served.

Assets referenced from inside style.css (hero-cage.png) are not covered: their
URLs live in the stylesheet, not the HTML.
"""

import hashlib
import re
import shutil
from pathlib import Path
from typing import Optional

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

# Stamped in frontend/*.html but never rewritten to url_for(): config.js is
# frontend-only (see VERBATIM above) and is stripped from the templates.
FRONTEND_ONLY = ["config.js"]

VERSION_RE = r"(?:\?v=[0-9a-f]{8})?"


def version_of(name: str) -> Optional[str]:
    """Short content hash, or None when the asset is not in frontend/."""
    path = FRONTEND / name
    if not path.exists():
        return None
    return hashlib.sha256(path.read_bytes()).hexdigest()[:8]


def stamp(html: str) -> str:
    """Point every asset reference at the current contents of that asset.

    Replaces any stamp already present, so running this twice over the same
    files is a no-op and the stamp never accumulates.
    """
    for asset in ASSETS + FRONTEND_ONLY:
        version = version_of(asset)
        if version is None:
            continue
        html = re.sub(
            '"' + re.escape(asset) + VERSION_RE + '"',
            f'"{asset}?v={version}"',
            html,
        )
    return html


def to_template(html: str) -> str:
    for asset in ASSETS:
        html = re.sub(
            '"' + re.escape(asset) + "(" + VERSION_RE + ')"',
            lambda m: "\"{{ url_for('static', filename='"
            + asset
            + "') }}"
            + m.group(1)
            + '"',
            html,
        )
    html = html.replace('"about.html"', "\"{{ url_for('about') }}\"")
    html = html.replace('"about.html#', "\"{{ url_for('about') }}#")
    html = html.replace('"index.html"', "\"{{ url_for('index') }}\"")
    html = html.replace('"index.html?', "\"{{ url_for('index') }}?")
    # config.js is frontend-only (see VERBATIM above).
    html = re.sub(
        r'^.*<script src="config\.js' + VERSION_RE + r'"></script>\n',
        "",
        html,
        flags=re.M,
    )
    return html


def main() -> None:
    TEMPLATES.mkdir(exist_ok=True)
    STATIC.mkdir(exist_ok=True)

    for page in ("index.html", "about.html"):
        source = FRONTEND / page
        stamped = stamp(source.read_text())
        if stamped != source.read_text():
            source.write_text(stamped)
            print(f"frontend/{page} (stamps updated)")
        (TEMPLATES / page).write_text(to_template(stamped))
        print(f"templates/{page}")

    for name in VERBATIM:
        shutil.copy2(FRONTEND / name, STATIC / name)
        print(f"static/{name}")


if __name__ == "__main__":
    main()
