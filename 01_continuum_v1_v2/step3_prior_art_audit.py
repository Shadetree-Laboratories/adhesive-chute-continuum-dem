"""
Step 3: OpenAlex Prior-Art Audit for Post-2001 Adhesive Curved/Convex Chute ODEs
================================================================================
Queries OpenAlex via the official `openalex_cli.py` (following the
literature-search-openalex skill rules: resolve before filter, CLI only,
no fabricated IDs, full URL listing) to audit:
  1. All works citing Roberts (2003) "Chute Performance and Design for Rapid Flow Conditions"
  2. All works citing Ilic, Roberts & Wheeler (2019) "Modelling bulk solid interactions in transfer chutes: Accelerated flow"
  3. All works by Michael J. Carr (University of Newcastle) on dynamic adhesion & WSM chutes
  4. Targeted searches for analytical/continuum adhesive chute ODEs & convex chute lift-off post-2001.

Saves structured audit table to:
  ./01_continuum_v1_v2/step3_prior_art_audit.csv
"""

import json
import os
import subprocess
from pathlib import Path
import pandas as pd

OUT_DIR = Path(__file__).resolve().parent
OA_DIR = OUT_DIR / "openalex_cache"
OA_DIR.mkdir(parents=True, exist_ok=True)
CLI = os.environ.get("OPENALEX_CLI", "openalex_cli.py")
SEL = "id,doi,display_name,publication_year,cited_by_count,primary_location,authorships,abstract_inverted_index,open_access,type"


def run_oa(args, out_file: Path):
    cmd = ["uv", "run", CLI] + args
    proc = subprocess.run(cmd, capture_output=True, text=True, encoding="utf-8", errors="replace")
    if proc.returncode != 0:
        print(f"[WARN] openalex_cli failed ({proc.returncode}): {args}\n  STDERR: {proc.stderr[:400]}")
        return None
    out_file.write_text(proc.stdout, encoding="utf-8")
    return json.loads(proc.stdout)


def reconstruct_abstract(inv):
    if not inv:
        return ""
    pos = {i: w for w, idxs in inv.items() for i in idxs}
    return " ".join(pos[k] for k in sorted(pos))


def short_id(oa_url):
    return oa_url.rstrip("/").split("/")[-1] if oa_url else ""


def main():
    # 1. Inspect the 5 already-fetched key benchmark works
    print("=" * 78)
    print("KEY BENCHMARK WORKS (SINGLETON GETS)")
    print("=" * 78)
    key_ids = {}
    for fname in ["get_roberts2003.json", "get_ilic2019_accel.json", "get_ilic2019_shear.json",
                  "get_carr2019.json", "get_ilic2013_thesis.json"]:
        p = OA_DIR / fname
        d = json.loads(p.read_text(encoding="utf-8-sig"))
        wid = short_id(d.get("id"))
        key_ids[fname] = wid
        ab = reconstruct_abstract(d.get("abstract_inverted_index"))
        print(f"[{d.get('publication_year')}] {wid} ({d.get('cited_by_count')} cit) {d.get('display_name')}")
        print(f"    DOI: {d.get('doi')} | URL: {d.get('id')} | OA: {(d.get('open_access') or {}).get('oa_url')}")
        print(f"    ABS: {ab[:500] if ab else '[No abstract indexed]'}\n")

    # 2. Query ALL works citing Roberts (2003) and Ilic et al. (2019) Accelerated Flow
    rob_id = key_ids["get_roberts2003.json"]
    ilic_id = key_ids["get_ilic2019_accel.json"]
    carr_id_work = key_ids["get_carr2019.json"]

    print("=" * 78)
    print(f"RUNNING CITATION-GRAPH & TARGETED QUERIES (cites:{rob_id}, cites:{ilic_id}, cites:{carr_id_work})")
    print("=" * 78)
    run_oa(["filter", "works", "--filter", f"cites:{rob_id}", "--sort", "cited_by_count:desc",
            "--select", SEL, "--per-page", "75"], OA_DIR / "q7_cites_roberts2003.json")
    run_oa(["filter", "works", "--filter", f"cites:{ilic_id}", "--sort", "cited_by_count:desc",
            "--select", SEL, "--per-page", "50"], OA_DIR / "q8_cites_ilic2019_accel.json")
    run_oa(["filter", "works", "--filter", f"cites:{carr_id_work}", "--sort", "cited_by_count:desc",
            "--select", SEL, "--per-page", "30"], OA_DIR / "q9_cites_carr2019.json")
    # Resolve Michael J. Carr author ID and fetch his chute/adhesion works
    carr_res = run_oa(["resolve", "authors", "Michael J. Carr", "--per-page", "5"], OA_DIR / "resolve_carr.json")
    carr_author_ids = []
    if isinstance(carr_res, list):
        for r in carr_res:
            print("  Resolved Carr candidate:", r.get("id"), "|", r.get("display_name"), "|", r.get("hint"))
            carr_author_ids.append(short_id(r.get("id")))
    if carr_author_ids:
        # Filter by UoN institution + Carr author IDs to avoid homonyms
        run_oa(["filter", "works", "--filter", f"authorships.author.id:{'|'.join(carr_author_ids)},authorships.institutions.id:I78757542",
                "--select", SEL, "--per-page", "40"], OA_DIR / "q10_carr_uon_works.json")

    # Targeted searches for adhesive continuum chute ODEs / convex chutes / self-cleaning
    run_oa(["filter", "works", "--filter", "publication_year:>2000", "--search",
            "chute flow cohesion adhesion continuum equation", "--select", SEL, "--per-page", "25"],
           OA_DIR / "q11_chute_adhesion_continuum_eq.json")
    run_oa(["filter", "works", "--filter", "publication_year:>2000", "--search",
            "convex chute bulk solid velocity", "--select", SEL, "--per-page", "25"],
           OA_DIR / "q12_convex_chute_velocity.json")

    # 3. Aggregate and classify ALL unique bulk-solids / transfer-chute works
    all_files = sorted(list(OA_DIR.glob("q*.json")) + list(OA_DIR.glob("get_*.json")))
    works = {}
    for fp in all_files:
        try:
            d = json.loads(fp.read_text(encoding="utf-8-sig"))
        except Exception:
            continue
        items = d.get("results", [d] if isinstance(d, dict) and "id" in d else [])
        for w in items:
            wid = w.get("id")
            if not wid:
                continue
            if wid not in works:
                works[wid] = {"work": w, "queries": set()}
            works[wid]["queries"].add(fp.stem)

    rows = []
    for wid, entry in works.items():
        w = entry["work"]
        title = w.get("display_name") or ""
        yr = w.get("publication_year") or 0
        cit = w.get("cited_by_count") or 0
        doi = w.get("doi") or ""
        loc = (w.get("primary_location") or {}).get("source") or {}
        venue = loc.get("display_name") or ""
        auths = ", ".join((a.get("author") or {}).get("display_name", "") for a in w.get("authorships", [])[:5])
        ab = reconstruct_abstract(w.get("abstract_inverted_index"))
        blob = (title + " " + ab).lower()

        # Filter to bulk-solids / transfer-chute / granular-chute domain
        is_domain = any(k in blob for k in [
            "transfer chute", "chute flow", "curved chute", "convex chute", "feed chute",
            "hood and spoon", "hood-and-spoon", "bulk solid", "bulk material", "conveyor transfer",
            "belt conveyor", "roberts", "wall friction", "wall adhesion", "wet and sticky", "chute design"
        ]) and not any(bad in blob for bad in [
            "peripheral arterial", "meander-belt", "toe pressure", "cold spray", "radiation heat transfer",
            "sub-micron porous", "drying and imbibition", "nuclear"
        ])
        if not is_domain:
            continue

        # Classify model type & features
        has_dem = any(k in blob for k in ["discrete element", "dem ", "(dem)", "dem-", "jkr", "sjkr"])
        has_cfd = any(k in blob for k in ["computational fluid dynamics", "cfd"])
        has_continuum = any(k in blob for k in ["continuum", "lumped parameter", "analytical", "equations of motion", "rapid flow", "accelerated flow", "shearing flow"])
        has_adhesion = any(k in blob for k in ["adhes", "sticky", "wsm", "cohes", "buildup", "build-up", "blockage", "hang-up"])
        has_convex_or_curved = any(k in blob for k in ["curved", "convex", "hood", "spoon", "cycloid", "parabol"])

        classes = []
        if has_continuum:
            classes.append("Continuum/Analytical")
        if has_dem:
            classes.append("DEM")
        if has_cfd:
            classes.append("CFD")
        if not classes:
            classes.append("Experimental/Design/Review")

        rows.append({
            "year": yr,
            "citations": cit,
            "title": title,
            "authors": auths,
            "venue": venue,
            "doi": doi,
            "openalex_url": wid,
            "oa_url": (w.get("open_access") or {}).get("oa_url") or "",
            "model_class": "+".join(classes),
            "mentions_adhesion_or_cohesion": has_adhesion,
            "mentions_curved_or_convex": has_convex_or_curved,
            "mentions_continuum": has_continuum,
            "matched_queries": ";".join(sorted(entry["queries"])),
            "abstract_snippet": ab[:450],
        })

    df = pd.DataFrame(rows).sort_values(
        by=["mentions_continuum", "mentions_adhesion_or_cohesion", "mentions_curved_or_convex", "citations"],
        ascending=[False, False, False, False]
    )
    csv_path = OUT_DIR / "step3_prior_art_audit.csv"
    df.to_csv(csv_path, index=False)

    print(f"\nTotal unique works scanned across all queries: {len(works)}")
    print(f"Relevant bulk-solids / transfer-chute works:   {len(df)}")
    print(f"  - Mentions continuum/analytical:             {df['mentions_continuum'].sum()}")
    print(f"  - Mentions adhesion/cohesion/sticky:         {df['mentions_adhesion_or_cohesion'].sum()}")
    print(f"  - Mentions BOTH continuum AND adhesion:      {(df['mentions_continuum'] & df['mentions_adhesion_or_cohesion']).sum()}")
    print(f"  - Mentions ALL THREE (cont+adhes+curved):    {(df['mentions_continuum'] & df['mentions_adhesion_or_cohesion'] & df['mentions_curved_or_convex']).sum()}")
    print(f"\nSaved full table to {csv_path}\n")

    print("=== TOP CANDIDATE PRIOR-ART WORKS (CONTINUUM OR ADHESION+CHUTE) ===")
    top = df[(df["mentions_continuum"]) | (df["mentions_adhesion_or_cohesion"] & df["mentions_curved_or_convex"]) | (df["matched_queries"].str.contains("cites_roberts2003|cites_ilic2019|get_|q10_carr"))]
    for _, r in top.head(40).iterrows():
        print(f"[{r['year']}] ({r['citations']:3d} cit) [{r['model_class']}] [Adh={r['mentions_adhesion_or_cohesion']}, Curv={r['mentions_curved_or_convex']}]")
        print(f"    {r['title']} — {r['authors']} ({r['venue']})")
        print(f"    {r['doi'] or r['openalex_url']}  | queries: {r['matched_queries']}")
        if r["abstract_snippet"]:
            print(f"    ABS: {r['abstract_snippet'][:320]}")


if __name__ == "__main__":
    main()
