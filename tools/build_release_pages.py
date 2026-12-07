#!/usr/bin/env python3
"""Build the ORCHID release pages (D-211, D-211a): /releases/ shows the full notice of the current release and an
archive of every earlier notice; /releases/v<version>/ holds each notice as published.

Everything on a notice is read from the release itself, never typed here:
  - the release section of CHANGELOG.md at the frozen orchid-data commit (what is released, checks, changes, known issues);
  - zenodo/dois.json and zenodo/metadata_numbers.json at that commit (dataset DOIs, counts);
  - releases/v<version>.extra.json in this repository (software and paper DOIs, frozen commit, the superseded
    "coming next" plan, errata appended later).
A published notice never changes except for errata appended in its extra file (releases never change).
Style: ORCHID brand (IBM Plex, site tokens in both themes, fixed evidence-class colours from orchid-brand figures.md).

usage: python tools/build_release_pages.py [--data-repo ~/projects/orchid-data]   (needs the `markdown` package)
"""
import argparse, html, json, re, subprocess
from pathlib import Path

import markdown
import orchid_cite

SITE = Path(__file__).resolve().parents[1]
REL = SITE / "releases"
E = html.escape
# evidence-class colours with fixed meanings (orchid-brand design-system/figures.md); always shown with a text label
EVIDENCE = [("ev_experimental", "Experimental", "#0072B2"), ("ev_model", "Model (CALPHAD / TDB)", "#D55E00"),
            ("ev_dft", "DFT", "#009E73"), ("ev_unspecified", "Unspecified", "#999999")]
STATS = [("values", "literature values"), ("lit_papers", "papers read"), ("lit_systems", "chemical systems"),
         ("pd_ok", "calculated phase diagrams"), ("reg_phases", "phases in the registry"), ("bib_papers", "papers in the bibliography")]


def git_show(repo, commit, path):
    return subprocess.run(["git", "-C", str(repo), "show", f"{commit}:{path}"], check=True,
                          capture_output=True, text=True).stdout


def changelog_section(text, version):
    m = re.search(rf"^## v{re.escape(version)}\b.*?$(.*?)(?=^## |\Z)", text, re.M | re.S)
    if not m:
        raise SystemExit(f"no CHANGELOG section for v{version}")
    head = text[m.start():text.index("\n", m.start())].lstrip("# ").strip()
    return head, m.group(1).strip()


def split_h3(section):
    """Intro text and the ### subsections, in order."""
    parts = re.split(r"^### (.+?)\s*$", section, flags=re.M)
    return parts[0].strip(), [(parts[i].strip(), parts[i + 1].strip()) for i in range(1, len(parts), 2)]


def md(s):
    out = markdown.markdown(s, extensions=["tables"])
    return re.sub(r"\b(10\.5281/zenodo\.\d+)\b(?![^<]*</a>)", lambda m: doi_link(m.group(1)), out)


def doi_link(d):
    return f'<a href="https://doi.org/{d}">{d}</a>'


def fmt(n):
    return f"{n:,}" if isinstance(n, int) else E(str(n))


CSS = """
@font-face{font-family:"IBM Plex Sans";font-weight:400;font-display:swap;src:url(UP/assets/logo/fonts/IBMPlexSans-Regular.ttf) format("truetype")}
@font-face{font-family:"IBM Plex Sans";font-weight:600;font-display:swap;src:url(UP/assets/logo/fonts/IBMPlexSans-SemiBold.ttf) format("truetype")}
body{font-family:"IBM Plex Sans",system-ui,-apple-system,"Segoe UI",sans-serif}
.notice{padding-bottom:8px}
.hero{position:relative;overflow:hidden;margin:22px 0 8px;padding:30px 26px 26px;border-radius:16px;border:1px solid var(--line);
 background:radial-gradient(120% 140% at 100% 0%,var(--accent2) 0%,transparent 60%),var(--card)}
.hero .mark{position:absolute;right:-10px;top:-20px;width:210px;opacity:.16;pointer-events:none}
.pill{display:inline-block;font-size:.78rem;font-weight:600;letter-spacing:.04em;text-transform:uppercase;color:var(--accent);
 background:var(--accent2);border-radius:999px;padding:3px 11px}
.hero h1{font-weight:600;font-size:clamp(2rem,6vw,3rem);margin:12px 0 2px;letter-spacing:-.01em}
.hero .sub{font-size:1.1rem;color:var(--muted);margin:0 0 16px}
.btns{display:flex;flex-wrap:wrap;gap:8px}
.btn{display:inline-block;text-decoration:none;font-weight:600;font-size:.93rem;border-radius:9px;padding:8px 14px;border:1px solid var(--accent);color:var(--accent)}
.btn.primary{background:var(--accent);color:var(--bg)}
.btn:hover{filter:brightness(1.08)}
.meta{color:var(--muted);font-size:.86rem;margin:14px 0 0;overflow-wrap:anywhere}
.stats{display:grid;grid-template-columns:repeat(auto-fit,minmax(150px,1fr));gap:12px;margin:18px 0}
.stat{background:var(--card);border:1px solid var(--line);border-radius:12px;padding:14px 16px}
.stat b{display:block;font-weight:600;font-size:1.65rem;line-height:1.1;color:var(--accent)}
.stat span{color:var(--muted);font-size:.9rem}
.evbar{display:flex;height:14px;border-radius:7px;overflow:hidden;margin:10px 0 8px;border:1px solid var(--line)}
.evbar i{display:block}
.evleg{display:flex;flex-wrap:wrap;gap:6px 18px;font-size:.9rem;margin:0;padding:0;list-style:none}
.evleg li{margin:0}.evleg s{display:inline-block;width:11px;height:11px;border-radius:3px;margin-right:6px;vertical-align:-1px;text-decoration:none}
.sec{margin-top:36px}
.sec>h2{font-weight:600;font-size:1.35rem;margin:0 0 4px}
.sec>p.k{color:var(--muted);margin:0 0 12px}
.cards{display:grid;grid-template-columns:repeat(auto-fit,minmax(250px,1fr));gap:12px}
.dcard{background:var(--card);border:1px solid var(--line);border-left:4px solid var(--accent);border-radius:12px;padding:14px 16px}
.dcard h3{margin:0 0 6px;font-size:1rem;font-weight:600}
.dcard p{margin:0 0 8px;color:var(--muted);font-size:.92rem}
.dcard .doi{font-size:.84rem;overflow-wrap:anywhere}
details.fold{background:var(--card);border:1px solid var(--line);border-radius:12px;margin:10px 0;padding:0 16px}
details.fold>summary{cursor:pointer;font-weight:600;padding:13px 0;list-style:none}
details.fold>summary::-webkit-details-marker{display:none}
details.fold>summary:before{content:"+";display:inline-block;width:1.2em;color:var(--accent)}
details.fold[open]>summary:before{content:"\\2212"}
details.fold>div{padding:0 0 12px;font-size:.95rem}
.next{border-radius:12px;padding:16px 18px;background:var(--accent2);border:1px solid var(--line)}
.next h3{margin:0 0 4px;font-weight:600}.next p{margin:0}
.errata{border-radius:12px;padding:12px 16px;border:1px dashed var(--line);background:var(--card)}
.errata ul{margin:0;padding-left:20px}
.timeline{list-style:none;padding:0;margin:0;border-left:2px solid var(--line)}
.timeline li{position:relative;padding:4px 0 14px 18px;margin:0}
.timeline li:before{content:"";position:absolute;left:-7px;top:9px;width:12px;height:12px;border-radius:50%;background:var(--accent)}
.timeline .when{color:var(--muted);font-size:.88rem}
table{border-collapse:collapse;width:100%;font-size:.92rem;display:block;overflow-x:auto}
th,td{border:1px solid var(--line);padding:6px 8px;text-align:left;vertical-align:top}
th{background:var(--accent2)}
:focus-visible{outline:2px solid var(--accent);outline-offset:2px}
"""


def page_shell(title, description, body, depth):
    """Head, header and footer from the About page, so that every release page matches the site."""
    about = (SITE / "about" / "index.html").read_text()
    style = "\n".join(re.findall(r"<style[^>]*>.*?</style>", about, re.S))
    header = re.search(r'<header class="ohead">.*?</header>\s*<script>.*?</script>', about, re.S).group(0)
    footer = re.search(r'<footer class="ofoot">.*?</footer>', about, re.S).group(0)
    up = "../" * depth
    fix = lambda s: (s.replace('href="../', f'href="{up}').replace('src="../', f'src="{up}')
                     .replace(' aria-current="page"', "").replace(f'href="{up}#releases"', f'href="{up}releases/" aria-current="page"'))
    css = CSS.replace("UP/", up)
    return (f'<!doctype html>\n<html lang="en">\n<head>\n<meta charset="utf-8">\n'
            f'<meta name="viewport" content="width=device-width,initial-scale=1">\n<title>{E(title)}</title>\n'
            f'<link rel="icon" type="image/svg+xml" href="{up}assets/logo/orchid-icon.svg">\n'
            f'<meta name="description" content="{E(description)}">\n{style}\n<style>{css}</style>\n</head>\n<body>\n'
            f'{fix(header)}\n<main class="wrap notice">\n{body}\n</main>\n{fix(footer)}\n</body>\n</html>\n')


def released_cards(text):
    """The 'What is released' table as cards; the remaining text (licences) below."""
    rows = [r for r in text.splitlines() if r.startswith("|")]
    rest = "\n".join(r for r in text.splitlines() if not r.startswith("|")).strip()
    cards = []
    for r in rows[2:]:
        c = [x.strip() for x in r.strip("|").split("|")]
        if len(c) >= 3:
            cards.append(f'<div class="dcard"><h3>{E(c[0])}</h3><p>{E(c[2])}</p><div class="doi">{doi_link(c[1])}</div></div>')
    return f'<div class="cards">{"".join(cards)}</div>' + (f'<div class="meta">{md(rest)}</div>' if rest else "")


def release_data_url(version):
    return "https://data.orchid-project.org/" + ("" if version == "2026.10" else "v" + version + "/")


def corrected_release_body(version, data_repo, ex, dois, nums, intro, stats, up):
    base = release_data_url(version)
    concepts = {'orchid-data': '10.5281/zenodo.23736064', 'literature': '10.5281/zenodo.23735568', 'espei': '10.5281/zenodo.23735787', 'phase-diagrams': '10.5281/zenodo.23735858', 'hulls': '10.5281/zenodo.23735890', 'dft-benchmark': '10.5281/zenodo.23735942', 'phase-registry': '10.5281/zenodo.23735969', 'assessed-phase-assemblages': '10.5281/zenodo.23735995', 'bibliography': '10.5281/zenodo.23736020'}
    cards = "".join(f'<div class="dcard"><h3>{E(orchid_cite.DATASETS[name][0])}</h3>'
                    f'<p>Version v{E(version)}: {doi_link(dois[name])}</p>'
                    f'<p>Concept DOI (all versions): {doi_link(concepts[name])}</p></div>' for name in concepts)
    # The opening paragraph is the concise public change note of the pinned release.
    summary = intro.split("\n\n", 1)[0]
    tag = "https://github.com/orchid-calphad/orchid-data/tree/v" + version
    return (f'<section class="hero"><span class="pill">Current release</span><h1>ORCHID v{E(version)}</h1>'
            f'<p class="sub">{E(ex["title"])} · published {E(ex["released"])}</p>'
            f'<div class="btns"><a class="btn primary" href="https://doi.org/{dois["orchid-data"]}">All data (Zenodo)</a>'
            f'<a class="btn" href="{base}">Browse the files</a><a class="btn" href="{tag}">GitHub tag v{E(version)}</a></div></section>'
            f'<div class="stats">{stats}</div><section class="sec"><h2>Changes and checks</h2>{md(summary)}'
            f'<p>Screening flags record acceptance and fitting eligibility; they do not certify correctness. '
            f'The release retains its October calibration files.</p>'
            f'<p><a href="{base}CHANGELOG.md">Full changelog and known limitations</a> · '
            f'<a href="{base}CHANGES_v2026.10-corrected.csv">Every changed record, diagram and hull</a> · '
            f'<a href="{base}DATASET_CARD.md">Dataset card</a></p>'
            f'<p>The original <a href="https://data.orchid-project.org/">October files</a> and '
            f'<a href="{up}releases/v2026.10/">October release notice</a> remain available at their existing links.</p>'
            f'<p>M. E. Bustamante identified the Cr–Ga temperature, Au–Fe eutectoid composition and SGTE phase-abbreviation issues.</p>'
            f'</section><section class="sec"><h2>Version and concept DOIs</h2><p>Use the version DOI to cite these exact files; '
            f'the concept DOI identifies the record across versions.</p><div class="cards">{cards}</div></section>')


def notice_body(version, data_repo, current, up):
    ex = json.loads((REL / f"v{version}.extra.json").read_text())
    commit = ex["data_repo_commit"]
    head, section = changelog_section(git_show(data_repo, commit, "CHANGELOG.md"), version)
    dois = json.loads(git_show(data_repo, commit, "zenodo/dois.json"))["dois"]
    nums = {k: v["value"] for k, v in json.loads(git_show(data_repo, commit, "zenodo/metadata_numbers.json"))["numbers"].items()}
    intro, subs = split_h3(section)
    cn = ex.get("coming_next")
    title_sub = head.split("—", 1)[-1].split("(")[0].strip()

    stats = "".join(f'<div class="stat"><b>{fmt(nums[k])}</b><span>{E(lbl)}</span></div>' for k, lbl in STATS if k in nums)
    if version == "2026.10.1":
        return corrected_release_body(version, data_repo, ex, dois, nums, intro, stats, up), ex
    tot = sum(nums[k] for k, _, _ in EVIDENCE)
    bar = "".join(f'<i style="width:{100 * nums[k] / tot:.2f}%;background:{c}" title="{E(lbl)}: {nums[k]:,}"></i>' for k, lbl, c in EVIDENCE)
    leg = "".join(f'<li><s style="background:{c}"></s>{E(lbl)} <b>{nums[k]:,}</b> ({100 * nums[k] / tot:.0f} %)</li>' for k, lbl, c in EVIDENCE)

    paper = ex["papers"][0] if ex.get("papers") else None
    btns = [f'<a class="btn primary" href="https://doi.org/{dois["orchid-data"]}">All data (Zenodo)</a>',
            f'<a class="btn" href="{E(release_data_url(version))}">Browse the files</a>']
    if paper:
        btns.append('<a class="btn" href="#papers">Papers</a>')
    btns.append(f'<a class="btn" href="{up}#cite">How to cite</a>')
    hero = (f'<section class="hero"><img class="mark" src="{up}assets/logo/orchid-mark-outlined.svg" alt="">'
            f'<span class="pill">{"Current release" if current else "Archived release"}</span>'
            f'<h1>ORCHID v{E(version)}</h1><p class="sub">{E(title_sub)} · released {E(ex["released"])}</p>'
            f'<div class="btns">{"".join(btns)}</div>'
            f'<p class="meta">Umbrella record {doi_link(dois["orchid-data"])} · data frozen at orchid-data commit <code>{E(commit)}</code></p></section>')

    blocks = [hero, f'<div class="stats">{stats}</div>',
              f'<section class="sec"><h2>Every value keeps its evidence class</h2><p class="k">Classes are never mixed. '
              f'Literature values in this release, by class:</p><div class="evbar" role="img" aria-label="Values by evidence class">{bar}</div>'
              f'<ul class="evleg">{leg}</ul></section>', f'<section class="sec">{md(intro)}</section>']
    folds = []
    for name, text in subs:
        if name.lower().startswith("what is released"):
            blocks.append(f'<section class="sec"><h2>What is released</h2><p class="k">Each dataset has its own DOI; the umbrella record links them all.</p>{released_cards(text)}</section>')
        elif cn and name == cn["replaces_changelog_heading"]:
            continue
        else:
            folds.append(f'<details class="fold"{" open" if not folds else ""}><summary>{E(name)}</summary><div>{md(text)}</div></details>')
    if folds:
        blocks.append(f'<section class="sec"><h2>Checks, changes and known issues</h2>{"".join(folds)}</section>')
    if cn:
        blocks.append(f'<section class="sec"><div class="next"><h3>{E(cn["heading"])}</h3><p>{E(cn["text"])}</p></div></section>')
    pp = "".join(f'<div class="dcard"><span class="pill">{E(p.get("kind", "Paper"))}</span><h3 style="margin-top:8px">{E(p["title"])}</h3>'
                 f'<p>{E(p["authors"])} ({E(p["year"])}). {E(p.get("note", ""))}</p><div class="doi">{doi_link(p["doi"])}'
                 + (f' · arXiv:<a href="https://arxiv.org/abs/{p["arxiv"]}">{p["arxiv"]}</a>' if p.get("arxiv") else "")
                 + "</div></div>" for p in ex.get("papers", []))
    if pp:
        blocks.append(f'<section class="sec" id="papers"><h2>Papers</h2><p class="k">Papers released with this version.</p><div class="cards">{pp}</div></section>')
    sw = "".join(f'<div class="dcard"><h3>{E(s["name"])}</h3><div class="doi">{doi_link(s["doi"])}</div></div>' for s in ex.get("software", []))
    if sw:
        blocks.append(f'<section class="sec" id="software"><h2>Software</h2><div class="cards">{sw}</div></section>')
    er = ("".join(f"<li><b>{E(e['date'])}</b>: {E(e['text'])}</li>" for e in ex["errata"])
          or "<li>None so far. Corrections to this release are published with a later release and listed here.</li>")
    blocks.append(f'<section class="sec" id="errata"><h2>Errata</h2><div class="errata"><ul>{er}</ul></div></section>')
    blocks.append(f'<section class="sec"><h2>Cite</h2><p>Cite the datasets you use, the umbrella record {doi_link(dois["orchid-data"])}, '
                  f'the original source of every value, and B. Hallstedt, Calphad 89 (2025) 102833 for the SGTE binary collection. '
                  f'Full references are on the <a href="{up}#cite">home page</a>.</p>'
                  f'<p class="meta">Built by <code>tools/build_release_pages.py</code> from the release itself. {E(ex["sources_note"])}</p></section>')
    return "\n".join(blocks), ex


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data-repo", default=str(Path.home() / "projects/orchid-data"))
    a = ap.parse_args()
    versions = sorted((p.name[1:-len(".extra.json")] for p in REL.glob("v*.extra.json")), reverse=True)
    cur, exs = versions[0], {}
    for v in versions:
        exs[v] = json.loads((REL / f"v{v}.extra.json").read_text())
        if v != cur and (REL / f"v{v}" / "index.html").is_file():
            continue
        body, exs[v] = notice_body(v, a.data_repo, current=(v == cur), up="../../")
        d = REL / f"v{v}"; d.mkdir(exist_ok=True)
        (d / "index.html").write_text(page_shell(f"ORCHID v{v} release notice",
                                                 f"Everything released in ORCHID v{v}: datasets, DOIs, counts, checks, changes, known issues and errata.",
                                                 body, depth=2))
    body, _ = notice_body(cur, a.data_repo, current=True, up="../")
    items = "".join(f'<li><a href="v{v}/"><b>ORCHID v{v}</b></a><div class="when">released {E(exs[v]["released"])}'
                    f'{" · current release" if v == cur else ""}</div></li>' for v in versions)
    landing = body + f'\n<section class="sec" id="archive"><h2>Archive of release notices</h2><p class="k">Each notice stays as it was published; errata are only appended.</p><ul class="timeline">{items}</ul></section>'
    (REL / "index.html").write_text(page_shell("ORCHID releases", f"The current ORCHID release (v{cur}) and the archive of earlier release notices.",
                                               landing, depth=1))
    print("built", ", ".join(f"v{v}" for v in versions), "| current", cur)


if __name__ == "__main__":
    main()
