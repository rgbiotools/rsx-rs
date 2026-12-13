#!/usr/bin/env python3
"""Fetch public adoption, download, and citation metrics for rsx-rs.

Queries only public, aggregate registry and scholarly APIs (crates.io, PyPI /
pypistats, GitHub, Crossref, OpenAlex, Zenodo) — no runtime telemetry is ever
collected by rsx binaries or libraries.

Outputs:
  - docs/source/_static/stats.json        (machine-readable JSON + history)
  - docs/figures/adoption_summary.svg     (clean bar chart for the docs page)
  - docs/orgmode/stats.org                (Sphinx / org-mode adoption dashboard)
"""

from __future__ import annotations

import datetime as dt
import json
import os
import sys
import urllib.error
import urllib.request
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parent.parent
STATS_JSON = ROOT / "docs" / "source" / "_static" / "stats.json"
STATS_SVG = ROOT / "docs" / "figures" / "adoption_summary.svg"
STATS_ORG = ROOT / "docs" / "orgmode" / "stats.org"

USER_AGENT = "rsx-rs-stats-bot/1.0 (+https://rsx.rgoswami.me/stats.html)"
DOI = "10.1186/s12859-026-06628-4"
REPO = "rgbiotools/rsx-rs"
ANTICS_SHARE_TOKEN = "e791a6fa-2abc-419f-9bb6-6bb0090e0f84"
ANTICS_DASHBOARD_URL = f"https://antics.turtletech.us/share/{ANTICS_SHARE_TOKEN}"
ANTICS_OVERVIEW_URL = f"https://antics-api.turtletech.us/share/{ANTICS_SHARE_TOKEN}/overview?period=30d"
ANTICS_WIDGET_PATH = (
    "9264460621014818abd7d4d9670e9ae1e3c5938ef2cf49e1871bbf328037c6dc."
    "dc9616c5e467b9e6e67c634300c76b1a2baa3b4787bdfac87c46cca0dd11a50b"
)
ANTICS_WIDGET_URL = f"https://antics-api.turtletech.us/d/{ANTICS_WIDGET_PATH}/widget"
ANTICS_READONLY_URL = f"https://antics-api.turtletech.us/d/{ANTICS_WIDGET_PATH}"


def fetch_json(url: str, extra_headers: dict[str, str] | None = None, timeout: int = 20) -> Any | None:
    headers = {"User-Agent": USER_AGENT, "Accept": "application/json"}
    if extra_headers:
        headers.update(extra_headers)
    req = urllib.request.Request(url, headers=headers)
    try:
        with urllib.request.urlopen(req, timeout=timeout) as resp:
            return json.loads(resp.read().decode("utf-8"))
    except (urllib.error.URLError, TimeoutError, json.JSONDecodeError, OSError) as exc:
        print(f"[warn] failed to fetch {url}: {exc}", file=sys.stderr)
        return None


def load_previous() -> dict[str, Any]:
    if STATS_JSON.exists():
        try:
            return json.loads(STATS_JSON.read_text(encoding="utf-8"))
        except json.JSONDecodeError:
            pass
    return {}


def fetch_crate(name: str, prev: dict[str, Any]) -> dict[str, Any]:
    data = fetch_json(f"https://crates.io/api/v1/crates/{name}")
    if not data or "crate" not in data:
        return prev
    c = data["crate"]
    return {
        "name": name,
        "latest_version": c.get("max_stable_version") or c.get("newest_version") or prev.get("latest_version", "n/a"),
        "downloads": int(c.get("downloads", 0)),
        "recent_downloads": int(c.get("recent_downloads") or 0),
        "versions": len(data.get("versions", [])),
        "url": f"https://crates.io/crates/{name}",
    }


def fetch_pypi(pkg: str, prev: dict[str, Any]) -> dict[str, Any]:
    meta = fetch_json(f"https://pypi.org/pypi/{pkg}/json")
    recent = fetch_json(f"https://pypistats.org/api/packages/{pkg}/recent")
    overall = fetch_json(f"https://pypistats.org/api/packages/{pkg}/overall?mirrors=false")

    out = dict(prev)
    out["name"] = pkg
    out["url"] = f"https://pypi.org/project/{pkg}/"
    if meta and "info" in meta:
        out["latest_version"] = meta["info"].get("version", out.get("latest_version", "n/a"))
        out["releases"] = len(meta.get("releases", {}))
    if recent and "data" in recent:
        out["last_day"] = int(recent["data"].get("last_day", 0))
        out["last_week"] = int(recent["data"].get("last_week", 0))
        out["last_month"] = int(recent["data"].get("last_month", 0))
    if overall and "data" in overall:
        total = sum(
            int(row.get("downloads", 0))
            for row in overall["data"]
            if row.get("category") == "without_mirrors"
        )
        out["downloads"] = total
    out.setdefault("latest_version", "n/a")
    out.setdefault("releases", 0)
    out.setdefault("downloads", 0)
    out.setdefault("last_month", 0)
    out.setdefault("last_week", 0)
    out.setdefault("last_day", 0)
    return out


def fetch_github(prev: dict[str, Any]) -> dict[str, Any]:
    headers: dict[str, str] = {}
    token = os.environ.get("GITHUB_TOKEN") or os.environ.get("GH_TOKEN")
    if token:
        headers["Authorization"] = f"Bearer {token}"

    repo = fetch_json(f"https://api.github.com/repos/{REPO}", headers)
    releases = fetch_json(f"https://api.github.com/repos/{REPO}/releases?per_page=100", headers)
    contributors = fetch_json(f"https://api.github.com/repos/{REPO}/contributors?per_page=100", headers)

    out = dict(prev)
    out["repo"] = REPO
    out["url"] = f"https://github.com/{REPO}"
    if isinstance(repo, dict) and "stargazers_count" in repo:
        out["stars"] = int(repo.get("stargazers_count", 0))
        out["forks"] = int(repo.get("forks_count", 0))
        out["watchers"] = int(repo.get("subscribers_count", 0))
        out["open_issues"] = int(repo.get("open_issues_count", 0))
    if isinstance(releases, list):
        out["release_count"] = len(releases)
        out["latest_tag"] = releases[0].get("tag_name", "n/a") if releases else "n/a"
        asset_downloads = 0
        for rel in releases:
            for asset in rel.get("assets", []):
                asset_downloads += int(asset.get("download_count", 0))
        out["release_downloads"] = asset_downloads
    if isinstance(contributors, list):
        out["contributors"] = len(contributors)

    for key in ("stars", "forks", "watchers", "open_issues", "release_count", "release_downloads", "contributors"):
        out.setdefault(key, 0)
    out.setdefault("latest_tag", "n/a")
    return out


def fetch_scholarly(prev: dict[str, Any]) -> dict[str, Any]:
    crossref = fetch_json(f"https://api.crossref.org/works/{DOI}")
    openalex = fetch_json(f"https://api.openalex.org/works/https://doi.org/{DOI}")
    zenodo = fetch_json("https://zenodo.org/api/records/20531538")

    out = dict(prev)
    out["doi"] = DOI
    if isinstance(crossref, dict) and "message" in crossref:
        out["crossref_citations"] = int(crossref["message"].get("is-referenced-by-count", 0))
    if isinstance(openalex, dict) and "cited_by_count" in openalex:
        out["openalex_citations"] = int(openalex.get("cited_by_count", 0))
    if isinstance(zenodo, dict) and isinstance(zenodo.get("stats"), dict):
        s = zenodo["stats"]
        # Record 20531538 is the concept DOI (20531539 is a version of the same concept).
        # Use unique_downloads / unique_views once across the concept to avoid double-counting.
        out["zenodo_downloads"] = int(s.get("unique_downloads") or s.get("downloads") or 0)
        out["zenodo_views"] = int(s.get("unique_views") or s.get("views") or 0)

    for key in (
        "crossref_citations",
        "openalex_citations",
        "zenodo_downloads",
        "zenodo_views",
    ):
        out.setdefault(key, 0)
    return out


def render_svg(stats: dict[str, Any]) -> str:
    channels = [
        ("PyPI: pyrsx", stats["pypi"]["downloads"], "#0ea5e9"),
        ("Zenodo Archive", stats["scholarly"]["zenodo_downloads"], "#f59e0b"),
        ("GitHub Releases", stats["github"]["release_downloads"], "#10b981"),
        ("crates.io: rsxcore", stats["crates"]["rsxcore"]["downloads"], "#6366f1"),
        ("crates.io: rsx-cli", stats["crates"]["rsx_cli"]["downloads"], "#4f46e5"),
    ]
    max_val = max((v for _, v, _ in channels), default=1)
    max_val = max(max_val, 1)

    width = 760
    bar_x = 185
    bar_max_w = 465
    row_h = 44
    top = 62
    height = top + len(channels) * row_h + 38

    lines = [
        f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {width} {height}" width="{width}" height="{height}" role="img" aria-label="rsx-rs cumulative downloads by distribution channel">',
        "  <style>",
        "    .bg { fill: #0f172a; rx: 12px; }",
        "    .title { font: 600 16px ui-sans-serif, system-ui, -apple-system, sans-serif; fill: #f8fafc; }",
        "    .sub { font: 400 12px ui-sans-serif, system-ui, -apple-system, sans-serif; fill: #94a3b8; }",
        "    .lbl { font: 500 13px ui-sans-serif, system-ui, -apple-system, sans-serif; fill: #e2e8f0; }",
        "    .val { font: 600 13px ui-monospace, SFMono-Regular, Menlo, monospace; fill: #f8fafc; }",
        "    .track { fill: #1e293b; }",
        "  </style>",
        f'  <rect class="bg" x="0" y="0" width="{width}" height="{height}" rx="12" />',
        '  <text class="title" x="24" y="32">rsx-rs Cumulative Downloads by Channel</text>',
        f'  <text class="sub" x="24" y="50">Updated {stats["updated_utc"][:10]} UTC · Total tracked downloads: {stats["totals"]["all_downloads"]:,}</text>',
    ]

    for idx, (label, val, color) in enumerate(channels):
        y = top + idx * row_h
        w = max(4, round((val / max_val) * bar_max_w)) if val > 0 else 4
        lines.append(f'  <text class="lbl" x="24" y="{y + 22}">{label}</text>')
        lines.append(f'  <rect class="track" x="{bar_x}" y="{y + 7}" width="{bar_max_w}" height="20" rx="5" />')
        lines.append(f'  <rect x="{bar_x}" y="{y + 7}" width="{w}" height="20" rx="5" fill="{color}" />')
        lines.append(f'  <text class="val" x="{bar_x + bar_max_w + 14}" y="{y + 22}">{val:,}</text>')

    lines.append(
        f'  <text class="sub" x="24" y="{height - 14}">Sources: crates.io, pypistats.org (non-mirror), GitHub Releases API, Zenodo API · EESSI HPC module loads are not centrally counted.</text>'
    )
    lines.append("</svg>")
    return "\n".join(lines) + "\n"


def render_org(stats: dict[str, Any]) -> str:
    c_core = stats["crates"]["rsxcore"]
    c_cli = stats["crates"]["rsx_cli"]
    py = stats["pypi"]
    gh = stats["github"]
    sc = stats["scholarly"]
    an = stats["antics"]
    tot = stats["totals"]
    updated = stats["updated_utc"][:10]
    citations = max(sc["crossref_citations"], sc["openalex_citations"])

    return f"""#+OPTIONS: author:nil
#+TITLE: Usage & Adoption Statistics
#+AUTHOR: Rohit Goswami, Ruhila Goswami

Public, aggregate adoption and distribution metrics for ~rsx~ refreshed
automatically each week from public registry and scholarly APIs. Machine-readable
snapshot (including longitudinal history):
[[https://rsx.rgoswami.me/_static/stats.json][stats.json]].

#+begin_export rst
.. note::

   **Privacy guarantee**: ``rsx`` binaries, ``rsxcore``, ``pyrsx``, and ``rsxr``
   contain **zero** runtime telemetry and never phone home. All figures below
   come exclusively from public package registries, GitHub Releases, and
   open bibliographic indexes. EESSI/EasyBuild HPC module loads are not
   centrally tracked and are therefore understated in raw download totals.

.. grid:: 1 2 4 4
   :gutter: 2

   .. grid-item-card:: Total Downloads
      :text-align: center

      **{tot["all_downloads"]:,}**

      crates.io + PyPI + GitHub + Zenodo

   .. grid-item-card:: GitHub Community
      :text-align: center

      **{gh["stars"]:,} stars · {gh["forks"]:,} forks**

      {gh["release_count"]} releases ({gh["latest_tag"]})

   .. grid-item-card:: Scholarly Citations
      :text-align: center

      **{citations:,}**

      *BMC Bioinformatics* (2026)

   .. grid-item-card:: HPC & Ecosystems
      :text-align: center

      **6 channels**

      crates.io · PyPI · EESSI · EasyBuild · GitHub · R

.. figure:: /_static/figures/adoption_summary.svg
   :alt: Bar chart of rsx-rs cumulative downloads across crates.io, PyPI, GitHub Releases, and Zenodo
   :align: center
   :width: 100%

   Cumulative tracked downloads as of {updated} UTC (updated weekly via GitHub Actions).
#+end_export

* Package Registries & Releases

| Channel | Package / Artifact | Latest | Total Downloads | Recent / Notes |
|---------+--------------------+--------+-----------------+----------------|
| [[https://crates.io/crates/rsxcore][crates.io (core)]] | =rsxcore= (Rust + C core) | ={c_core["latest_version"]}= | {c_core["downloads"]:,} | {c_core["recent_downloads"]:,} (90d) · {c_core["versions"]} versions |
| [[https://crates.io/crates/rsx-cli][crates.io (CLI)]] | =rsx-cli= (=rsx= binary) | ={c_cli["latest_version"]}= | {c_cli["downloads"]:,} | {c_cli["recent_downloads"]:,} (90d) · {c_cli["versions"]} versions |
| [[https://pypi.org/project/pyrsx/][PyPI]] | =pyrsx= (Python wheels) | ={py["latest_version"]}= | {py["downloads"]:,} | {py["last_month"]:,} (30d) · {py["releases"]} releases |
| [[https://github.com/rgbiotools/rsx-rs/releases][GitHub Releases]] | Prebuilt binaries & installers | ={gh["latest_tag"]}= | {gh["release_downloads"]:,} | {gh["release_count"]} tagged releases |
| [[https://github.com/EESSI/software-layer/pull/1681][EESSI 2026.06]] | =rsx/0.2.10-GCCcore-15.2.0= | =0.2.10= | HPC CVMFS | Contributed by Ruhila Goswami ([[https://github.com/easybuilders/easybuild-easyconfigs/pull/26973][EasyBuild #26973]]) |
| [[https://github.com/rgbiotools/rsx-rs/tree/main/rsx-r][R (=rsxr=)]] | In-process =rsx.h= bindings | =0.2.0= | CRAN-ready | 3.5 MB offline tarball, =R CMD check --as-cran= clean |

* Scholarly Impact & Reproducibility Archives

| Source | Identifier | Citations / Downloads | Views / Notes |
|--------+------------+-----------------------+---------------|
| *BMC Bioinformatics* (2026) | [[https://doi.org/10.1186/s12859-026-06628-4][doi:10.1186/s12859-026-06628-4]] | {sc["crossref_citations"]:,} (Crossref) / {sc["openalex_citations"]:,} (OpenAlex) | Peer-reviewed reference article |
| Zenodo Concept Archive | [[https://doi.org/10.5281/zenodo.20531538][doi:10.5281/zenodo.20531538]] | {sc["zenodo_downloads"]:,} unique downloads | {sc["zenodo_views"]:,} unique views (all versions incl. =20531539=) |

* Documentation Traffic

Documentation pages on =rsx.rgoswami.me= use cookieless, privacy-respecting
[[https://antics.turtletech.us/][Antics]] analytics (outbound link clicks and
aggregate pageviews only; no cookies, no cross-site tracking). Over the last
30 days: *{an["visitor_days_30d"]:,}* visitor-days and *{an["pageviews_30d"]:,}*
pageviews.

- [[{ANTICS_DASHBOARD_URL}][Open full interactive Antics public dashboard]]
- [[{ANTICS_READONLY_URL}][Open standalone read-only 30-day traffic report]]

#+begin_export rst
.. raw:: html

   <div style="margin: 1rem 0;">
     <iframe
       src="{ANTICS_WIDGET_URL}"
       title="rsx.rgoswami.me live 30-day documentation traffic (Antics)"
       loading="lazy"
       referrerpolicy="no-referrer"
       style="width: 100%; max-width: 720px; height: 320px; border: 0; border-radius: 8px; display: block; margin: 0 auto;"
     ></iframe>
   </div>
#+end_export

* Updating These Statistics

This page and =docs/source/_static/stats.json= are regenerated automatically
every Monday by =.github/workflows/update_stats.yml= using
=scripts/fetch_stats.py=. Last updated: *{stats["updated_utc"]}*.
"""


def fetch_antics(prev: dict[str, Any]) -> dict[str, Any]:
    out: dict[str, Any] = {
        "dashboard_url": ANTICS_DASHBOARD_URL,
        "widget_url": ANTICS_WIDGET_URL,
        "visitor_days_30d": int(prev.get("visitor_days_30d", 0)),
        "pageviews_30d": int(prev.get("pageviews_30d", 0)),
    }
    data = fetch_json(ANTICS_OVERVIEW_URL)
    if isinstance(data, dict):
        summary = data.get("overview", {}).get("summary", {})
        if isinstance(summary, dict):
            if "visitor_days" in summary:
                out["visitor_days_30d"] = int(summary["visitor_days"])
            if "total_pageviews" in summary:
                out["pageviews_30d"] = int(summary["total_pageviews"])
    return out


def main() -> int:
    prev = load_previous()
    now = dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    today = now[:10]

    prev_crates = prev.get("crates", {})
    rsxcore = fetch_crate("rsxcore", prev_crates.get("rsxcore", {}))
    rsx_cli = fetch_crate("rsx-cli", prev_crates.get("rsx_cli", {}))
    pypi = fetch_pypi("pyrsx", prev.get("pypi", {}))
    github = fetch_github(prev.get("github", {}))
    scholarly = fetch_scholarly(prev.get("scholarly", {}))
    antics = fetch_antics(prev.get("antics", {}))

    all_downloads = (
        rsxcore["downloads"]
        + rsx_cli["downloads"]
        + pypi["downloads"]
        + github["release_downloads"]
        + scholarly["zenodo_downloads"]
    )

    history = [h for h in prev.get("history", []) if isinstance(h, dict) and h.get("date") != today]
    history.append(
        {
            "date": today,
            "crates_rsxcore": rsxcore["downloads"],
            "crates_rsx_cli": rsx_cli["downloads"],
            "pypi_pyrsx": pypi["downloads"],
            "github_releases": github["release_downloads"],
            "github_stars": github["stars"],
            "all_downloads": all_downloads,
        }
    )
    history = history[-365:]

    stats: dict[str, Any] = {
        "updated_utc": now,
        "crates": {"rsxcore": rsxcore, "rsx_cli": rsx_cli},
        "pypi": pypi,
        "github": github,
        "scholarly": scholarly,
        "antics": antics,
        "ecosystems": {
            "eessi": {
                "stack": "2026.06",
                "module": "rsx/0.2.10-GCCcore-15.2.0",
                "pr": "https://github.com/EESSI/software-layer/pull/1681",
                "contributor": "Ruhila Goswami (@RuhiRG)",
            },
            "easybuild": {
                "easyconfig": "rsx-0.2.10-GCCcore-15.2.0.eb",
                "pr": "https://github.com/easybuilders/easybuild-easyconfigs/pull/26973",
                "contributor": "Ruhila Goswami (@RuhiRG)",
            },
            "cran": {
                "package": "rsxr",
                "version": "0.2.0",
                "tarball_mb": 3.5,
                "status": "submission-ready",
            },
        },
        "totals": {
            "all_downloads": all_downloads,
            "crates_downloads": rsxcore["downloads"] + rsx_cli["downloads"],
        },
        "history": history,
    }

    STATS_JSON.parent.mkdir(parents=True, exist_ok=True)
    STATS_SVG.parent.mkdir(parents=True, exist_ok=True)
    STATS_ORG.parent.mkdir(parents=True, exist_ok=True)

    STATS_JSON.write_text(json.dumps(stats, indent=2) + "\n", encoding="utf-8")
    STATS_SVG.write_text(render_svg(stats), encoding="utf-8")
    STATS_ORG.write_text(render_org(stats), encoding="utf-8")

    print(
        f"Updated stats ({now}): "
        f"rsxcore={rsxcore['downloads']}, rsx-cli={rsx_cli['downloads']}, "
        f"pyrsx={pypi['downloads']}, gh_releases={github['release_downloads']}, "
        f"stars={github['stars']}, total={all_downloads}"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
