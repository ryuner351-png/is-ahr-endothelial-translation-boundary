#!/usr/bin/env python3
"""Fetch PubMed metadata and verify every manuscript DOI against Crossref."""

from __future__ import annotations

import difflib
import json
import re
import time
import urllib.parse
import urllib.request
from pathlib import Path


PROJECT = Path(r"C:\Users\yunar\Desktop\1214\IS_endothelial_program")
OUT = PROJECT / "paper"
PMIDS = [
    "23636172", "26860885", "39105397", "26659566", "33406025",
    "32260489", "38940381", "28411233", "33481059", "31972507",
    "25482161", "39334140", "37414304", "40961933", "38984053",
    "37342006", "36394956", "29775417", "41227374", "25605792",
    "26771021", "31506348", "36068241", "21752957", "31578193",
    "37639336", "42761496", "42575456", "30846559", "37130011",
    "24599027", "34088950", "30419824", "25528681", "33787284",
    "33118835", "39443792", "35732739", "36790929", "31915373",
    "41310709", "40335066", "37587341", "33969404", "36769209",
    "40089572", "29724730", "39907700", "37586410", "22121215",
    "29059365", "39571905",
]
ARTICLE_NUMBERS = {
    "32260489": "229",
    "36394956": "e158183",
    "41227374": "1729",
    "36769209": "2887",
}


def clean_journal(name: str) -> str:
    lowered = name.lower()
    if lowered.startswith("advanced science"):
        return "Advanced Science"
    if lowered.startswith("journal of molecular medicine"):
        return "Journal of Molecular Medicine"
    if lowered.startswith("faseb journal"):
        return "FASEB Journal"
    if lowered.startswith("journal of the american society of nephrology"):
        return "Journal of the American Society of Nephrology"
    if lowered.startswith("integrative biology"):
        return "Integrative Biology"
    if lowered.startswith("plos one") or lowered.startswith("plos one"):
        return "PLoS One"
    if lowered.startswith("nucleic acids research"):
        return "Nucleic Acids Research"
    return name


def normalize(text: str) -> str:
    return re.sub(r"[^a-z0-9]+", " ", text.lower()).strip()


def fetch_pubmed():
    out = {}
    for start in range(0, len(PMIDS), 20):
        batch = PMIDS[start : start + 20]
        url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?" + urllib.parse.urlencode(
            {"db": "pubmed", "id": ",".join(batch), "retmode": "json"}
        )
        data = json.load(urllib.request.urlopen(url, timeout=30))["result"]
        for pmid in batch:
            out[pmid] = data[pmid]
    return out


def crossref(doi: str):
    url = "https://api.crossref.org/works/" + urllib.parse.quote(doi, safe="")
    last = None
    for attempt in range(4):
        try:
            req = urllib.request.Request(
                url, headers={"User-Agent": "IS-endothelial-manuscript/1.0"}
            )
            return json.load(urllib.request.urlopen(req, timeout=30))["message"]
        except Exception as exc:  # noqa: BLE001
            last = exc
            time.sleep(2 * (attempt + 1))
    raise RuntimeError(f"Crossref failed for {doi}: {last}")


def main():
    pubmed = fetch_pubmed()
    records = []
    for number, pmid in enumerate(PMIDS, start=1):
        x = pubmed[pmid]
        doi = next(
            (a["value"] for a in x.get("articleids", []) if a["idtype"] == "doi"),
            "",
        )
        if not doi:
            raise RuntimeError(f"No DOI for PMID {pmid}")
        cr = crossref(doi)
        cr_title = " ".join(cr.get("title", [""]))
        similarity = difflib.SequenceMatcher(
            None, normalize(x["title"]), normalize(cr_title)
        ).ratio()
        if similarity < 0.75:
            raise RuntimeError(
                f"Title mismatch PMID {pmid}, DOI {doi}: similarity={similarity:.3f}"
            )
        authors = [a["name"] for a in x.get("authors", [])]
        records.append(
            {
                "number": number,
                "pmid": pmid,
                "doi": doi,
                "crossref_title": cr_title,
                "crossref_container": " ".join(cr.get("container-title", [])),
                "crossref_issued": cr.get("issued", {}).get("date-parts"),
                "title": x["title"],
                "publisher_title": x["title"],
                "authors": authors,
                "journal": x["fulljournalname"],
                "pubdate": x["pubdate"],
                "volume": x.get("volume", ""),
                "issue": x.get("issue", ""),
                "pages": x.get("pages", ""),
                "doi_title_similarity": round(similarity, 4),
                "verified": True,
            }
        )
        print(number, pmid, doi, f"similarity={similarity:.3f}", flush=True)
        time.sleep(0.15)
    (OUT / "references_verified.json").write_text(
        json.dumps(records, ensure_ascii=False, indent=2), encoding="utf-8"
    )

    lines = []
    for r in records:
        authors = r["authors"]
        author_text = ", ".join(authors[:6]) + (", et al." if len(authors) > 6 else ".")
        year_match = re.search(r"(19|20)\d{2}", r["pubdate"])
        year = year_match.group(0) if year_match else r["pubdate"]
        pages = r["pages"] or ARTICLE_NUMBERS.get(r["pmid"], "")
        volume = r["volume"]
        issue = f"({r['issue']})" if r["issue"] else ""
        location = f"{volume}{issue}"
        if pages:
            location += f":{pages}"
        location = f";{location}" if location else ""
        lines.append(
            f"{r['number']}. {author_text} {r['title']} {clean_journal(r['journal'])}. "
            f"{year}{location}. doi:{r['doi']}."
        )
    (OUT / "references_formatted.txt").write_text(
        "\n".join(lines) + "\n", encoding="utf-8"
    )
    print("Verified references:", len(records))


if __name__ == "__main__":
    main()
