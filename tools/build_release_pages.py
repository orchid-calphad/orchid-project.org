#!/usr/bin/env python3
"""Build the ORCHID release pages (D-211, D-211a): /releases/ shows the full notice of the current release and an
archive of every earlier notice; /releases/v<version>/ holds each notice as published.

Everything on a notice is read from the release itself, never typed here:
  - the release section of CHANGELOG.md at the frozen orchid-data commit (what is released, checks, changes, known issues);
  - zenodo/dois.json and zenodo/metadata_numbers.json at that commit (dataset DOIs, counts);
  - releases/v<version>.extra.json in this repository (software and paper DOIs, frozen commit, errata appended later).
A published notice never changes except for errata appended in its extra file (releases never change).

usage: python tools/build_release_pages.py [--data-repo ~/projects/orchid-data]   (needs the `markdown` package)
"""
import argparse, html, json, re, subprocess
from pathlib import Path

import markdown

SITE = Path(__file__).resolve().parents[1]
REL = SITE / "releases"


def git_show(repo, commit, path):
    return subprocess.run(["git", "-C", str(repo), "show", f"{commit}:{path}"], check=True,
                          capture_output=True, text=True).stdout


def changelog_section(text, version):
    m = re.search(rf"^## v{re.escape(version)}\b.*?$(.*?)(?=^## |\Z)", text, re.M | re.S)
    if not m:
        raise SystemExit(f"no CHANGELOG section for v{version}")
    head = text[m.start():text.index("\n", m.start())].lstrip("# ").strip()
    return head, m.group(1).strip()


def page_shell(title, description, body, depth):
    """Head, header and footer copied from the About page so that every release page matches the site."""
    about = (SITE / "about" / "index.html").read_text()
    style = re.search(r"<style>.*?</style>", about, re.S).group(0)
    header = re.search(r'<header class="ohead">.*?</header>\s*<script>.*?</script>', about, re.S).group(0)
    footer = re.search(r'<footer class="ofoot">.*?</footer>', about, re.S).group(0)
    up = "../" * depth
    fix = lambda s: s.replace('href="../', f'href="{up}').replace('src="../', f'src="{up}').replace(' aria-current="page"', "").replace(f'href="{up}#releases"', f'href="{up}releases/"')
    extra = ("<style>.notice h2{margin-top:30px}.notice table{border-collapse:collapse;width:100%;font-size:.93rem;display:block;overflow-x:auto}"
             ".notice th,.notice td{border:1px solid var(--line);padding:6px 8px;text-align:left;vertical-align:top}"
             ".notice th{background:var(--accent2)}.rmeta{color:var(--muted)}.arch li{margin:8px 0}</style>")
    return (f'<!doctype html>\n<html lang="en">\n<head>\n<meta charset="utf-8">\n'
            f'<meta name="viewport" content="width=device-width,initial-scale=1">\n<title>{html.escape(title)}</title>\n'
            f'<link rel="icon" type="image/svg+xml" href="{up}assets/logo/orchid-icon.svg">\n'
            f'<meta name="description" content="{html.escape(description)}">\n{style}\n{extra}\n</head>\n<body>\n'
            f'{fix(header)}\n<main class="wrap notice">\n{body}\n</main>\n{fix(footer)}\n</body>\n</html>\n')


def doi_link(d):
    return f'<a href="https://doi.org/{d}">{d}</a>'


def notice_body(version, data_repo):
    ex = json.loads((REL / f"v{version}.extra.json").read_text())
    commit = ex["data_repo_commit"]
    head, section = changelog_section(git_show(data_repo, commit, "CHANGELOG.md"), version)
    dois = json.loads(git_show(data_repo, commit, "zenodo/dois.json"))["dois"]
    cn = ex.get("coming_next")
    if cn:  # the published "coming next" plan is superseded by the next official release (PI, 27 Nov 2026)
        pat = rf"^### {re.escape(cn['replaces_changelog_heading'])}\s*$.*?(?=^### |\Z)"
        assert re.search(pat, section, re.M | re.S), "coming-next heading not found"
        section = re.sub(pat, f"### {cn['heading']}\n\n{cn['text']}\n\n", section, flags=re.M | re.S)
    md = markdown.markdown(section, extensions=["tables"])
    md = re.sub(r"\b(10\.5281/zenodo\.\d+)\b(?![^<]*</a>)", lambda m: doi_link(m.group(1)), md)
    sw = "".join(f"<li>{html.escape(s['name'])}: {doi_link(s['doi'])}</li>" for s in ex["software"])
    pp = "".join(f"<li>{html.escape(p['name'])}: {doi_link(p['doi'])}"
                 + (f' (arXiv:<a href="https://arxiv.org/abs/{p["arxiv"]}">{p["arxiv"]}</a>)' if p.get("arxiv") else "")
                 + "</li>" for p in ex["papers"])
    er = ("".join(f"<li><b>{html.escape(e['date'])}</b>: {html.escape(e['text'])}</li>" for e in ex["errata"])
          or "<li>None so far. Corrections to this release are published with a later release and listed here.</li>")
    body = (f"<h1>ORCHID v{html.escape(version)}</h1>\n"
            f'<p class="rmeta">{html.escape(head)} · released {html.escape(ex["released"])} · '
            f'umbrella record {doi_link(dois["orchid-data"])} · data frozen at orchid-data commit <code>{html.escape(commit)}</code></p>\n'
            f"{md}\n<h2>Software and paper</h2>\n<ul>{sw}{pp}</ul>\n"
            f'<h2 id="errata">Errata</h2>\n<ul>{er}</ul>\n'
            f'<h2>Cite</h2>\n<p>Cite the datasets you use, the umbrella record {doi_link(dois["orchid-data"])}, the original source '
            f'of every value, and B. Hallstedt, Calphad 89 (2025) 102833 for the SGTE binary collection. '
            f'Full references are on the <a href="../../#cite">home page</a>.</p>\n'
            f'<p class="muted">Built by <code>tools/build_release_pages.py</code> from the release itself. {html.escape(ex["sources_note"])}</p>')
    return body, ex


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data-repo", default=str(Path.home() / "projects/orchid-data"))
    a = ap.parse_args()
    versions = sorted((p.name[1:-len(".extra.json")] for p in REL.glob("v*.extra.json")), reverse=True)
    notices = {}
    for v in versions:
        body, ex = notice_body(v, a.data_repo)
        notices[v] = (body, ex)
        d = REL / f"v{v}"; d.mkdir(exist_ok=True)
        (d / "index.html").write_text(page_shell(f"ORCHID v{v} release notice",
                                                 f"Everything released in ORCHID v{v}: datasets, DOIs, counts, checks, changes, known issues and errata.",
                                                 body, depth=2))
    cur = versions[0]
    body, ex = notices[cur]
    body = body.replace('href="../../#cite"', 'href="../#cite"')
    arch = "".join(f'<li><a href="v{v}/">ORCHID v{v}</a> · released {html.escape(notices[v][1]["released"])}</li>' for v in versions[1:])
    landing = ('<p class="rmeta"><b>Current release.</b> Earlier releases are listed in the <a href="#archive">archive</a> below.</p>\n'
               + body + '\n<h2 id="archive">Archive of earlier release notices</h2>\n'
               + (f'<ul class="arch">{arch}</ul>' if arch else f'<p>v{cur} is the first ORCHID release; its notice is kept at <a href="v{cur}/">v{cur}/</a>.</p>'))
    (REL / "index.html").write_text(page_shell("ORCHID releases",
                                               f"The current ORCHID release (v{cur}) and the archive of earlier release notices.",
                                               landing, depth=1))
    print("built", ", ".join(f"v{v}" for v in versions), "| current", cur)


if __name__ == "__main__":
    main()
