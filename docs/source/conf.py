import os
import sys

sys.path.insert(0, os.path.abspath("../../subprojects/doxyrest/sphinx"))

project = "rsx-rs"
copyright = "2024--present, rsx-rs developers"
author = "Rohit Goswami, Ruhila Goswami"
release = "0.7.0"

extensions = [
    "doxyrest",
    "cpplexer",
    "sphinx.ext.autodoc",
    "sphinx.ext.intersphinx",
    "sphinxcontrib_rust",
    "sphinx_rustdoc_postprocess",
    "sphinx_click",
    "sphinx_design",
    "sphinx_copybutton",
    "sphinx_tabs.tabs",
    "sphinxcontrib.bibtex",
]

bibtex_bibfiles = ["references.bib"]
bibtex_default_style = "alpha"
bibtex_reference_style = "author_year"

templates_path = ["_templates"]
exclude_patterns = []

html_theme = "shibuya"
html_static_path = ["_static"]
html_favicon = "_static/favicon.png"
html_title = "rsx-rs documentation"
html_baseurl = "https://rsx.rgoswami.me/"
# CSS via setup() so it loads after theme (readcon-core pattern)
# html_css_files left empty on purpose

# Edit-this-page + repo-stats (Shibuya / LODE readcon-core pattern).
# Narrative lives in docs/orgmode/; sidebar override points edit links at .org.
# Generated RST under docs/source/ stays gitignored (build artifact).
html_context = {
    "source_type": "github",
    "source_user": "rgbiotools",
    "source_repo": "rsx-rs",
    "source_version": "main",
    "source_docs_path": "/docs/orgmode/",
}

html_sidebars = {
    "**": [
        "sidebars/localtoc.html",
        "sidebars/repo-stats.html",
        "sidebars/edit-this-page.html",
    ],
}

html_theme_options = {
    "github_url": "https://github.com/rgbiotools/rsx-rs",
    "accent_color": "indigo",
    "dark_code": True,
    "globaltoc_expand_depth": 1,
    "light_logo": "_static/logo-light.svg",
    "dark_logo": "_static/logo-dark.svg",
    "og_image_url": "https://rsx.rgoswami.me/_static/preview.png",
    "nav_links": [
        {"title": "Quickstart", "url": "tutorials/quickstart"},
        {
            "title": "Bindings",
            "children": [
                {
                    "title": "Language bindings",
                    "url": "reference/bindings",
                    "summary": "CLI, Python (pyrsx), R (rsxr), C matrix",
                },
                {
                    "title": "Rust API",
                    "url": "reference/rust-api",
                    "summary": "rsxcore crate reference",
                },
                {
                    "title": "C API",
                    "url": "reference/c-api",
                    "summary": "cbindgen / Doxyrest",
                },
                {
                    "title": "R integration",
                    "url": "howto/r-integration",
                    "summary": "In-process rsxr and CLI subprocess",
                },
                {
                    "title": "MCP Server",
                    "url": "howto/mcp",
                    "summary": "Stdio JSON-RPC 2.0 integration",
                },
            ],
        },
        {
            "title": "Reference",
            "children": [
                {"title": "Commands", "url": "reference/commands", "summary": "CLI flags"},
                {"title": "Glossary", "url": "reference/glossary", "summary": "Terms"},
                {"title": "FAQ", "url": "howto/faq", "summary": "Common questions"},
            ],
        },
        {
            "title": "Project",
            "children": [
                {"title": "News", "url": "news", "summary": "Releases, EESSI & milestones"},
                {"title": "Usage stats", "url": "stats", "summary": "Downloads, citations & ecosystem"},
                {"title": "Architecture", "url": "explanation/architecture"},
                {"title": "Benchmarks", "url": "explanation/benchmarks"},
                {"title": "Power", "url": "explanation/power", "summary": "What the commands find, and when they fail"},
                {"title": "Citation", "url": "explanation/citation"},
            ],
        },
        {
            "title": "Ecosystem",
            "children": [
                {
                    "title": "Research Portal",
                    "url": "https://research.rgoswami.me/software/",
                    "summary": "Software portfolio, adoption stats, and papers",
                    "external": True,
                },
                {
                    "title": "SciMap",
                    "url": "https://scimap.rgoswami.me/",
                    "summary": "Interactive research & software map",
                    "external": True,
                },
                {
                    "title": "eOn",
                    "url": "https://eondocs.org/",
                    "summary": "Long-timescale atomistic kinetics and saddle searches",
                    "external": True,
                },
                {
                    "title": "GPRidge",
                    "url": "https://gpridge.rgoswami.me/",
                    "summary": "Gaussian-process surrogate saddle-point acceleration",
                    "external": True,
                },
                {
                    "title": "rgpot",
                    "url": "https://rgpot.rgoswami.me/",
                    "summary": "Potential-energy library and Cap'n Proto RPC server",
                    "external": True,
                },
                {
                    "title": "rgsafemath",
                    "url": "https://rgsafemath.rgoswami.me/",
                    "summary": "Certified IEEE-754 kernels & Q16.112 Ozaki-II GEMM",
                    "external": True,
                },
                {
                    "title": "d-SEAMS",
                    "url": "https://docs.dseams.info/",
                    "summary": "Deferred structural elucidation for molecular trajectories",
                    "external": True,
                },
                {
                    "title": "rgpycrumbs",
                    "url": "https://rgpycrumbs.rgoswami.me/",
                    "summary": "Reproducible scientific Python CLI & plotting helpers",
                    "external": True,
                },
                {
                    "title": "chemparseplot",
                    "url": "https://chemparseplot.rgoswami.me/",
                    "summary": "Publication plots for NEB, surfaces, and trajectories",
                    "external": True,
                },
                {
                    "title": "anneal",
                    "url": "https://anneal.rgoswami.me/",
                    "summary": "Bound-constrained global optimization and simulated annealing in Rust",
                    "external": True,
                },
            ],
        },
    ],
}

copybutton_prompt_text = r">>> |\.\.\. |\$ |In \[\d*\]: | {2,5}\.\.\.: | {5,8}: |R> "
copybutton_prompt_is_regexp = True
copybutton_exclude = ".linenos, .gp, .go"
copybutton_line_continuation_character = "\\"
copybutton_here_doc_delimiter = "EOF"

intersphinx_mapping = {
    "python": ("https://docs.python.org/3", None),
}

rust_crates = {
    "rsx_core": os.path.abspath("../../rsxcore/"),
}
rust_doc_dir = os.path.join(os.path.dirname(os.path.abspath(__file__)), "crates")
rust_rustdoc_fmt = "rst"
rust_generate_mode = "always"

rustdoc_postprocess_toctree_target = "reference/rust-api.rst"
rustdoc_postprocess_toctree_rst = """
Rust API (``rsx_core``)
-----------------------

.. toctree::
   :maxdepth: 2

   ../crates/rsx_core/lib
"""


def _write_sitemap(app, exception):
    if exception is not None or app.builder.name != "html":
        return
    import datetime
    from pathlib import Path
    from xml.sax.saxutils import escape

    base = html_baseurl.rstrip("/") + "/"
    outdir = Path(app.outdir)
    skip = {"search.html", "genindex.html", "404.html"}
    today = datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%d")
    urls = []
    for html_file in sorted(outdir.rglob("*.html")):
        rel = html_file.relative_to(outdir).as_posix()
        if rel in skip or rel.startswith("_"):
            continue
        loc = base if rel == "index.html" else base + rel
        if rel == "index.html":
            prio = "1.0"
        elif "/" not in rel or rel.startswith(("tutorials/", "howto/", "reference/", "explanation/")):
            prio = "0.8"
        else:
            prio = "0.5"
        urls.append(
            f"  <url><loc>{escape(loc)}</loc><lastmod>{today}</lastmod><priority>{prio}</priority></url>"
        )
    xml = (
        '<?xml version="1.0" encoding="UTF-8"?>\n'
        '<urlset xmlns="http://www.sitemaps.org/schemas/sitemap/0.9">\n'
        + "\n".join(urls)
        + "\n</urlset>\n"
    )
    (outdir / "sitemap.xml").write_text(xml, encoding="utf-8")


def _clip_chars(text, limit=155):
    """One line, at most ``limit`` characters, cut on a word."""
    text = " ".join(str(text).split())
    if len(text) <= limit:
        return text
    window = text[:limit]
    space = window.rfind(" ")
    if space >= 40:
        window = window[:space]
    return window.rstrip(".,;:")


def _rsx_page_meta(app, pagename, templatename, context, doctree):
    """Distinct description and canonical URL for each HTML page.

    The index is ``https://rsx.rgoswami.me/``. Every other page keeps
    ``/<pagename>.html``, the same loc ``_write_sitemap`` publishes.
    """
    raw = ""
    if pagename == "rust-items":
        context["title"] = "Index of Rust items"
        raw = "Browse the rsx-rs Rust API by name and follow each entry to its reference page."
    meta = context.get("meta")
    if isinstance(meta, dict):
        raw = str(meta.get("description") or raw).strip()
    if not raw and doctree is not None:
        from docutils import nodes

        for node in doctree.findall(nodes.paragraph):
            text = " ".join(node.astext().split())
            if text:
                raw = text
                break
    if not raw:
        raw = (
            "Exact Gram and certified statistical genetics kernels "
            "for RAD-seq sex determination."
        )
    context["rsx_description"] = _clip_chars(raw, 155)
    # Shibuya chooses a large card when the page declares a cover.
    page_meta = dict(meta or {})
    page_meta["cover"] = (
        page_meta.get("cover") or page_meta.get("image") or html_theme_options["og_image_url"]
    )
    page_meta["description"] = context["rsx_description"]
    context["meta"] = page_meta
    context["rsx_title"] = " ".join(str(context.get("title") or project).split())
    master = getattr(app.config, "master_doc", "index")
    if pagename in ("index", master):
        context["rsx_canonical_url"] = "https://rsx.rgoswami.me/"
    else:
        context["rsx_canonical_url"] = "https://rsx.rgoswami.me/" + pagename + ".html"


def _read_rust_source(app, docname, source):
    """Normalize generated reST after the Rust extensions run."""
    if docname.startswith("crates/"):
        from fix_doc_links import fix_rust_text

        source[0] = fix_rust_text(source[0])


def _write_sota_well_known(app, exception):
    if exception is not None or app.builder.name != "html":
        return
    import hashlib
    import json
    from pathlib import Path

    out = Path(app.outdir)
    base = "https://rsx.rgoswami.me"
    skill_slug = "rsx-rs"
    skill_desc = (
        "Navigate rsx-rs documentation for RAD-seq sex determination, "
        "streaming CLI commands, Rust/Python/R/C bindings, and MCP tools."
    )
    skill_md = (
        "---\n"
        f"name: {skill_slug}\n"
        f"description: {skill_desc}\n"
        "---\n\n"
        "# rsx-rs Documentation\n\n"
        f"- Canonical docs: {base}/\n"
        "- Source repository: https://github.com/rgbiotools/rsx-rs\n"
        f"- Concise Markdown index: {base}/llms.txt\n"
        f"- Full Markdown manual: {base}/llms-full.txt\n"
        f"- Sitemap: {base}/sitemap.xml\n"
        f"- Security contact (RFC 9116): {base}/.well-known/security.txt\n\n"
        "## Content negotiation\n\n"
        f"Request `{base}/` with `Accept: text/markdown` for Markdown output.\n"
    )
    well_known = out / ".well-known" / "agent-skills"
    skill_dir = well_known / skill_slug
    skill_dir.mkdir(parents=True, exist_ok=True)
    skill_path = skill_dir / "SKILL.md"
    skill_path.write_text(skill_md, encoding="utf-8")
    digest = hashlib.sha256(skill_path.read_bytes()).hexdigest()
    payload = {
        "$schema": "https://schemas.agentskills.io/discovery/0.2.0/schema.json",
        "skills": [
            {
                "name": skill_slug,
                "type": "skill-md",
                "description": skill_desc,
                "url": f"{base}/.well-known/agent-skills/{skill_slug}/SKILL.md",
                "digest": f"sha256:{digest}",
            }
        ],
    }
    (well_known / "index.json").write_text(
        json.dumps(payload, ensure_ascii=False, indent=2) + "\n",
        encoding="utf-8",
    )
    (out / ".well-known" / "security.txt").write_text(
        "-----BEGIN PGP SIGNED MESSAGE-----\n"
        "Hash: SHA512\n"
        "\n"
        "Contact: mailto:rgoswami@ieee.org\n"
        "Expires: 2027-12-31T23:59:59Z\n"
        "Encryption: openpgp4fpr:74b1f67d8e43a94a755407689ccce36402cb49a6\n"
        "Preferred-Languages: en\n"
        "Canonical: https://rsx.rgoswami.me/.well-known/security.txt\n"
        "\n"
        "-----BEGIN PGP SIGNATURE-----\n"
        "\n"
        "iHUEARYKAB0WIQTLWnIjE7Jxfx+YNxaG0nKo6W94UwUCazc5DAAKCRCG0nKo6W94\n"
        "U5CWAQDFGieMiXmQl4ZPWwj7mo2l818PMbmX9IO4G1XDaK1UPQD/esldE2vMRlhL\n"
        "+PcwIolY0hMXRimpbWJwH3hmPyPsmQw=\n"
        "=O28F\n"
        "-----END PGP SIGNATURE-----\n",
        encoding="utf-8",
    )


def setup(app):
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "scripts"))
    app.connect("source-read", _read_rust_source)

    # priority > default so we load *after* doxyrest-pygments.css (which paints
    # many Pygments names #000 !important and wins on equal/earlier cascade).
    app.add_css_file("custom.css", priority=1000)
    app.connect("html-page-context", _rsx_page_meta)
    app.connect("build-finished", _write_sitemap)
    app.connect("build-finished", _write_sota_well_known)


html_extra_path = ["404.html", "robots.txt", "llms.txt", "llms-full.txt", "feed.xml", "_headers", "_routes.json"]
