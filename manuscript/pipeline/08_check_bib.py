#!/usr/bin/env python3
"""08_check_bib.py -- merge research/*.bib into paper/refs.bib and check every DOI against Crossref.

    python3 -I 08_check_bib.py [--merge] [--check]

--merge  writes paper/refs.bib (first occurrence of each key; Li2009bwa -> Li2009, Li2012fmd -> Li2012)
--check  resolves each DOI at api.crossref.org and compares title (token overlap), year and first
         author family name; writes paper/refs_check.tsv. Entries without a DOI are listed as such.
"""
import argparse, glob, json, os, re, sys, time, urllib.request, urllib.parse, collections

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, "..")
ALIAS = {"Li2009bwa": "Li2009", "Li2012fmd": "Li2012"}


def entries(path):
    txt = open(path).read()
    for m in re.finditer(r"@(\w+)\s*\{\s*([^,\s]+)\s*,(.*?)\n\}", txt, re.S):
        yield m.group(2), m.group(0)


def field(body, name):
    m = re.search(r"\b%s\s*=\s*(\{((?:[^{}]|\{[^{}]*\})*)\}|\"([^\"]*)\"|(\d+))" % name, body, re.I | re.S)
    if not m:
        return None
    return (m.group(2) or m.group(3) or m.group(4) or "").strip()


def norm(s):
    s = re.sub(r"\\[a-zA-Z]+|[{}\\\"'`^~]", "", s or "").lower()
    return set(w for w in re.findall(r"[a-z0-9]+", s) if len(w) > 2)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--merge", action="store_true")
    ap.add_argument("--check", action="store_true")
    a = ap.parse_args()
    out = os.path.join(ROOT, "paper", "refs.bib")
    if a.merge:
        seen = collections.OrderedDict()
        for f in sorted(glob.glob(os.path.join(ROOT, "research", "*.bib"))):
            for k, e in entries(f):
                if k in ALIAS:
                    continue
                seen.setdefault(k, e)
        with open(out, "w") as o:
            o.write("% Merged from manuscript/research/*.bib by pipeline/08_check_bib.py\n\n")
            for k, e in seen.items():
                o.write(e + "\n\n")
        print("wrote %d entries to %s" % (len(seen), out))
    if a.check:
        rows = []
        for k, e in entries(out):
            doi = field(e, "doi")
            title, year = field(e, "title"), field(e, "year")
            auth = field(e, "author") or ""
            first = re.sub(r"[{}\\\"'`^~]", "", auth.split(" and ")[0].split(",")[0]).strip().lower()
            if not doi:
                rows.append((k, "", "NO_DOI", "", year or "", "", title or ""))
                continue
            url = "https://api.crossref.org/works/" + urllib.parse.quote(doi)
            try:
                req = urllib.request.Request(url, headers={"User-Agent": "brewery-manuscript-bibcheck/1.0"})
                js = json.load(urllib.request.urlopen(req, timeout=30))["message"]
            except Exception as ex:
                rows.append((k, doi, "UNRESOLVED", str(ex)[:60], year or "", "", title or ""))
                continue
            ct = " ".join(js.get("title") or [])
            cy = ""
            for kk in ("published-print", "published-online", "issued"):
                if js.get(kk, {}).get("date-parts"):
                    cy = str(js[kk]["date-parts"][0][0]); break
            ca = ((js.get("author") or [{}])[0].get("family") or "").lower()
            t1, t2 = norm(title), norm(ct)
            ov = len(t1 & t2) / max(1, len(t1 | t2))
            years = set()
            for kk in ("published-print", "published-online", "issued", "created"):
                if js.get(kk, {}).get("date-parts"):
                    years.add(str(js[kk]["date-parts"][0][0]))
            status = []
            if ov < 0.6: status.append("TITLE(%.2f)" % ov)
            if year and year not in years: status.append("YEAR(%s vs %s)" % (year, "/".join(sorted(years))))
            fa = re.sub(r"[^a-z]", "", first)
            if ca and fa and re.sub(r"[^a-z]", "", ca) not in fa and fa not in re.sub(r"[^a-z]", "", ca):
                status.append("AUTHOR(%s vs %s)" % (first, ca))
            rows.append((k, doi, "OK" if not status else ";".join(status), "%.2f" % ov, year or "", cy, ct[:90]))
            time.sleep(0.2)
        with open(os.path.join(ROOT, "paper", "refs_check.tsv"), "w") as o:
            o.write("key\tdoi\tstatus\ttitle_overlap\tbib_year\tcrossref_year\tcrossref_title\n")
            for r in rows:
                o.write("\t".join(r) + "\n")
        bad = [r for r in rows if r[2] != "OK"]
        print("%d entries, %d OK, %d flagged" % (len(rows), len(rows) - len(bad), len(bad)))
        for r in bad:
            print("\t".join(r[:6]))


if __name__ == "__main__":
    main()
