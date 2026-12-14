#!/usr/bin/env python3
"""Write the contributors list of the Contribute page from contributors.json of orchid-data.

  python3 tools/render_contributors.py <path to orchid-data/contributors.json> [--check]

The list between the markers in contribute/index.html is generated; do not edit it by hand. One table row per person in the file: the name they gave, affiliation and ORCID iD
if they gave them, and the kind of contribution. People are added to the file only with their agreement to be named. The same file writes CONTRIBUTORS.md in
orchid-data (contributions/tools/orchid_contrib.py credit), so the two lists cannot differ."""
import html, json, sys
from pathlib import Path

PAGE = Path(__file__).resolve().parents[1] / "contribute" / "index.html"
BEGIN, END = "<!-- contributors:begin (tools/render_contributors.py) -->", "<!-- contributors:end -->"
ROLES = {"corrections": "corrections", "reviews": "reviews", "data": "data", "assessments": "assessments", "code": "code", "papers": "paper suggestions"}


def block(people):
    rows = []
    for p in sorted(people, key=lambda p: p["name"].split()[-1].lower()):
        orcid = html.escape(p.get("orcid") or "")
        link = f'<a href="https://orcid.org/{orcid}">{orcid}</a>' if orcid else ""
        roles = html.escape(", ".join(ROLES[r] for r in p["roles"]))
        rows.append(f"<tr><td>{html.escape(p['name'])}</td><td>{html.escape(p.get('affiliation') or '')}</td><td>{link}</td><td>{roles}</td></tr>")
    return "\n".join(rows)


def main(argv):
    src, check = Path(argv[0]), "--check" in argv
    people = json.loads(src.read_text(encoding="utf-8"))["contributors"]
    text = PAGE.read_text(encoding="utf-8")
    i, j = text.index(BEGIN) + len(BEGIN), text.index(END)
    new = text[:i] + "\n" + block(people) + "\n" + text[j:]
    if check:
        print("contributors: up to date" if new == text else "contributors: page differs from contributors.json")
        return 0 if new == text else 1
    PAGE.write_text(new, encoding="utf-8")
    print(f"contributors: wrote {len(people)} to contribute/index.html")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
